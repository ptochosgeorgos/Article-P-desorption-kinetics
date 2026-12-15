# ==============================================================================
# Clean, Fair Bayesian Model Suite (Yield & Strict Whole-Plant P-Uptake)
# + Point-wise PSIS-LOO + 5-Fold Leave-One-Site-Out CV (LOSO-CV)
# ==============================================================================
# Prerequisite: run `Rscript notebooks/build_clean_data.R` first to create
#   data/D_agro_clean.rds and data/D_soil_QI_clean.rds.
#
# Run on OnDemand cluster from repo root OR notebooks/:
#   Rscript notebooks/cluster_bayesian_offload.R
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(brms)
  library(loo)
  library(lme4)
})

# Auto-detect cmdstanr vs rstan backend
use_cmdstan <- requireNamespace("cmdstanr", quietly = TRUE) &&
               !is.null(tryCatch(cmdstanr::cmdstan_version(), error = function(e) NULL))
brms_backend <- if (use_cmdstan) "cmdstanr" else "rstan"
cat("Using brms backend:", brms_backend, "\n")

# Resolve paths cleanly from either repo root or notebooks/
root_dir <- if (file.exists("data/D_agro_clean.rds")) "." else ".."
data_dir <- file.path(root_dir, "data")
mod_dir  <- file.path(root_dir, "models_clean")
if (!dir.exists(mod_dir)) dir.create(mod_dir, recursive = TRUE)

# Cluster parallelism (adapts automatically to available CPUs)
avail_cores <- parallel::detectCores(logical = FALSE)
if (is.na(avail_cores) || avail_cores < 4) avail_cores <- 4L
chains_n  <- 4L
threads_n <- max(1L, floor(avail_cores / chains_n))
iter_n    <- 3000L
warmup_n  <- 1000L
cat(sprintf("Compute config: %d physical cores -> %d chains x %d threads/chain (%d iter, %d warmup)\n",
            avail_cores, chains_n, threads_n, iter_n, warmup_n))

# ------------------------------------------------------------------------------
# 1. LOAD CLEAN DATASETS
# ------------------------------------------------------------------------------
d_agro <- readRDS(file.path(data_dir, "D_agro_clean.rds"))
d_soil <- readRDS(file.path(data_dir, "D_soil_QI_clean.rds"))

# Exact complete-case datasets for Yield (n=3408) and Strict Whole-Plant Uptake (n=3137)
d_Y <- d_agro %>%
  filter(!is.na(annual_yield_mp_DM)) %>%
  droplevels()

d_U <- d_agro %>%
  filter(!is.na(annual_P_uptake)) %>%
  droplevels()

cat(sprintf("Loaded clean datasets: Yield n = %d (%d crops, %d sites) | Uptake n = %d (%d crops, %d sites)\n",
            nrow(d_Y), nlevels(d_Y$crop), nlevels(d_Y$site),
            nrow(d_U), nlevels(d_U$crop), nlevels(d_U$site)))

# ------------------------------------------------------------------------------
# 2. CLEAN, WEAKLY INFORMATIVE, NON-DOUBLE-DIPPED PRIORS
# ------------------------------------------------------------------------------
# All covariates are z-scored (mean 0, SD 1), so normal(0, 0.5) on every beta
# allows up to exp(+-1) = [0.37x, 2.7x] modulation of K_eff per SD without blowing up HMC.
# lnKbase is on the unconstrained log scale, scale-matched for P_CO2 vs P_AAE10.

priors_base_Y <- c(
  prior(normal(0, 20), class = "b"),
  prior(normal(0, 50), class = "Intercept"),
  prior(exponential(0.1), class = "sd"),
  prior(normal(2, 1.5), class = "b", dpar = "sigma")
)

priors_base_U <- c(
  prior(normal(0, 10), class = "b"),
  prior(normal(0, 20), class = "Intercept"),
  prior(exponential(0.2), class = "sd"),
  prior(normal(1.5, 1.5), class = "b", dpar = "sigma")
)

make_nl_priors_Y <- function(stp_type = c("co2", "aae"), beta_pars = character(0)) {
  stp_type <- match.arg(stp_type)
  lnk_prior <- if (stp_type == "co2") {
    prior(normal(-0.5, 1.5), nlpar = "lnKbase")   # median ~ 0.6 mg/kg P_CO2
  } else {
    prior(normal(3.5, 1.5), nlpar = "lnKbase")    # median ~ 33 mg/kg P_AAE10
  }
  pr <- c(
    prior(normal(100, 80), nlpar = "A", lb = 0),
    prior(normal(0.5, 1.5), nlpar = "alpha"),      # logit scale -> inv_logit(0.5) = 0.62
    lnk_prior,
    prior(exponential(0.1), class = "sd", nlpar = "A"),
    prior(normal(2.0, 1.5), class = "b", dpar = "sigma")
  )
  for (bp in beta_pars) {
    pr <- c(pr, set_prior("normal(0, 0.5)", nlpar = bp))
  }
  pr
}

make_nl_priors_U <- function(stp_type = c("co2", "aae"), beta_pars = character(0)) {
  stp_type <- match.arg(stp_type)
  lnk_prior <- if (stp_type == "co2") {
    prior(normal(-0.5, 1.5), nlpar = "lnKbase")
  } else {
    prior(normal(3.5, 1.5), nlpar = "lnKbase")
  }
  pr <- c(
    prior(normal(35, 25), nlpar = "Vmax", lb = 0),
    prior(normal(0.0, 1.5), nlpar = "alpha"),      # logit scale -> inv_logit(0) = 0.50
    lnk_prior,
    prior(exponential(0.2), class = "sd", nlpar = "Vmax"),
    prior(normal(1.5, 1.5), class = "b", dpar = "sigma")
  )
  for (bp in beta_pars) {
    pr <- c(pr, set_prior("normal(0, 0.5)", nlpar = bp))
  }
  pr
}

# ------------------------------------------------------------------------------
# 3. MODEL FORMULAS (100% Symmetric & Standardized Across All 6 Architectures)
# ------------------------------------------------------------------------------
# Yield: Y = A * ((1 / (1 + exp(-alpha))) * Keff + STP) / (Keff + STP), Keff = exp(lnKbase + sum(beta * Z))
# Uptake: U = Vmax * ((1 / (1 + exp(-alpha))) * Keff + STP) / (Keff + STP)
# Using elementary (1 / (1 + exp(-alpha))) ensures 100% native compatibility in both Stan C++ and R post-processing!
# Crop-specific heteroskedastic residual SD: sigma ~ crop - 1

f_Y_base_co2 <- bf(annual_yield_mp_DM ~ Y_ref_DM * Class_CO2 + (1 | site/year_f), sigma ~ crop - 1)
f_Y_base_aae <- bf(annual_yield_mp_DM ~ Y_ref_DM * Class_AAE + (1 | site/year_f), sigma ~ crop - 1)

f_Y_null_co2 <- bf(
  annual_yield_mp_DM ~ A * ((1 / (1 + exp(-alpha))) * exp(lnKbase) + soil_0_20_P_CO2) /
                           (exp(lnKbase) + soil_0_20_P_CO2),
  A ~ crop - 1 + (1 | site/year_f),
  alpha ~ crop - 1,
  lnKbase ~ crop - 1,
  sigma ~ crop - 1,
  nl = TRUE
)

f_Y_heur_co2 <- bf(
  annual_yield_mp_DM ~ A * ((1 / (1 + exp(-alpha))) * exp(lnKbase + betapH * z_pH + betaClay * z_ln_clay + betaCorg * z_ln_Corg + betaCa * z_ln_Ca + betaN * z_fert_N + betaTemp * z_juv_temp + betaPrec * z_juv_prec) + soil_0_20_P_CO2) /
                           (exp(lnKbase + betapH * z_pH + betaClay * z_ln_clay + betaCorg * z_ln_Corg + betaCa * z_ln_Ca + betaN * z_fert_N + betaTemp * z_juv_temp + betaPrec * z_juv_prec) + soil_0_20_P_CO2),
  A ~ crop - 1 + (1 | site/year_f),
  alpha ~ crop - 1,
  lnKbase ~ crop - 1,
  betapH + betaClay + betaCorg + betaCa + betaN + betaTemp + betaPrec ~ 1,
  sigma ~ crop - 1,
  nl = TRUE
)

f_Y_heur_aae <- bf(
  annual_yield_mp_DM ~ A * ((1 / (1 + exp(-alpha))) * exp(lnKbase + betapH * z_pH + betaClay * z_ln_clay + betaCorg * z_ln_Corg + betaCa * z_ln_Ca + betaN * z_fert_N + betaTemp * z_juv_temp + betaPrec * z_juv_prec) + soil_0_20_P_AAE10) /
                           (exp(lnKbase + betapH * z_pH + betaClay * z_ln_clay + betaCorg * z_ln_Corg + betaCa * z_ln_Ca + betaN * z_fert_N + betaTemp * z_juv_temp + betaPrec * z_juv_prec) + soil_0_20_P_AAE10),
  A ~ crop - 1 + (1 | site/year_f),
  alpha ~ crop - 1,
  lnKbase ~ crop - 1,
  betapH + betaClay + betaCorg + betaCa + betaN + betaTemp + betaPrec ~ 1,
  sigma ~ crop - 1,
  nl = TRUE
)

f_Y_mech_co2 <- bf(
  annual_yield_mp_DM ~ A * ((1 / (1 + exp(-alpha))) * exp(lnKbase + betainvb * z_ln_inv_b + betak * z_ln_k_site + betaN * z_fert_N + betaTemp * z_juv_temp + betaPrec * z_juv_prec) + soil_0_20_P_CO2) /
                           (exp(lnKbase + betainvb * z_ln_inv_b + betak * z_ln_k_site + betaN * z_fert_N + betaTemp * z_juv_temp + betaPrec * z_juv_prec) + soil_0_20_P_CO2),
  A ~ crop - 1 + (1 | site/year_f),
  alpha ~ crop - 1,
  lnKbase ~ crop - 1,
  betainvb + betak + betaN + betaTemp + betaPrec ~ 1,
  sigma ~ crop - 1,
  nl = TRUE
)

# Uptake formulas (strict whole-plant kg P/ha, identical symmetric covariate sets!)
f_U_base_co2 <- bf(annual_P_uptake ~ P_up_norm * Class_CO2 + (1 | site/year_f), sigma ~ crop - 1)
f_U_base_aae <- bf(annual_P_uptake ~ P_up_norm * Class_AAE + (1 | site/year_f), sigma ~ crop - 1)

f_U_null_co2 <- bf(
  annual_P_uptake ~ Vmax * ((1 / (1 + exp(-alpha))) * exp(lnKbase) + soil_0_20_P_CO2) /
                           (exp(lnKbase) + soil_0_20_P_CO2),
  Vmax ~ crop - 1 + (1 | site/year_f),
  alpha ~ crop - 1,
  lnKbase ~ crop - 1,
  sigma ~ crop - 1,
  nl = TRUE
)

f_U_heur_co2 <- bf(
  annual_P_uptake ~ Vmax * ((1 / (1 + exp(-alpha))) * exp(lnKbase + betapH * z_pH + betaClay * z_ln_clay + betaCorg * z_ln_Corg + betaCa * z_ln_Ca + betaN * z_fert_N + betaTemp * z_juv_temp + betaPrec * z_juv_prec) + soil_0_20_P_CO2) /
                           (exp(lnKbase + betapH * z_pH + betaClay * z_ln_clay + betaCorg * z_ln_Corg + betaCa * z_ln_Ca + betaN * z_fert_N + betaTemp * z_juv_temp + betaPrec * z_juv_prec) + soil_0_20_P_CO2),
  Vmax ~ crop - 1 + (1 | site/year_f),
  alpha ~ crop - 1,
  lnKbase ~ crop - 1,
  betapH + betaClay + betaCorg + betaCa + betaN + betaTemp + betaPrec ~ 1,
  sigma ~ crop - 1,
  nl = TRUE
)

f_U_heur_aae <- bf(
  annual_P_uptake ~ Vmax * ((1 / (1 + exp(-alpha))) * exp(lnKbase + betapH * z_pH + betaClay * z_ln_clay + betaCorg * z_ln_Corg + betaCa * z_ln_Ca + betaN * z_fert_N + betaTemp * z_juv_temp + betaPrec * z_juv_prec) + soil_0_20_P_AAE10) /
                           (exp(lnKbase + betapH * z_pH + betaClay * z_ln_clay + betaCorg * z_ln_Corg + betaCa * z_ln_Ca + betaN * z_fert_N + betaTemp * z_juv_temp + betaPrec * z_juv_prec) + soil_0_20_P_AAE10),
  Vmax ~ crop - 1 + (1 | site/year_f),
  alpha ~ crop - 1,
  lnKbase ~ crop - 1,
  betapH + betaClay + betaCorg + betaCa + betaN + betaTemp + betaPrec ~ 1,
  sigma ~ crop - 1,
  nl = TRUE
)

f_U_mech_co2 <- bf(
  annual_P_uptake ~ Vmax * ((1 / (1 + exp(-alpha))) * exp(lnKbase + betainvb * z_ln_inv_b + betak * z_ln_k_site + betaN * z_fert_N + betaTemp * z_juv_temp + betaPrec * z_juv_prec) + soil_0_20_P_CO2) /
                           (exp(lnKbase + betainvb * z_ln_inv_b + betak * z_ln_k_site + betaN * z_fert_N + betaTemp * z_juv_temp + betaPrec * z_juv_prec) + soil_0_20_P_CO2),
  Vmax ~ crop - 1 + (1 | site/year_f),
  alpha ~ crop - 1,
  lnKbase ~ crop - 1,
  betainvb + betak + betaN + betaTemp + betaPrec ~ 1,
  sigma ~ crop - 1,
  nl = TRUE
)

# ------------------------------------------------------------------------------
# 4. HELPER FUNCTIONS: FITTING, DIAGNOSTICS, P_CRIT, CONDITIONAL CURVES
# ------------------------------------------------------------------------------
heur_betas <- c("betapH", "betaClay", "betaCorg", "betaCa", "betaN", "betaTemp", "betaPrec")
mech_betas <- c("betainvb", "betak", "betaN", "betaTemp", "betaPrec")

get_diagnostics <- function(mod, loo_obj) {
  s_fix <- summary(mod)$fixed
  np <- nuts_params(mod)
  n_div <- sum(np$Value[np$Parameter == "divergent__"])
  k_vals <- loo_obj$diagnostics$pareto_k
  data.frame(
    max_Rhat     = round(max(s_fix[, "Rhat"], na.rm = TRUE), 4),
    min_Bulk_ESS = round(min(s_fix[, "Bulk_ESS"], na.rm = TRUE), 0),
    min_Tail_ESS = round(min(s_fix[, "Tail_ESS"], na.rm = TRUE), 0),
    n_divergent  = n_div,
    n_pareto_gt07 = sum(k_vals > 0.7, na.rm = TRUE),
    pct_pareto_gt07 = round(100 * mean(k_vals > 0.7, na.rm = TRUE), 2)
  )
}

get_rmse_pair <- function(mod, y) {
  p_cond <- fitted(mod)[, "Estimate"]
  p_marg <- fitted(mod, re_formula = NA)[, "Estimate"]
  list(
    cond = sqrt(mean((y - p_cond)^2, na.rm = TRUE)),
    marg = sqrt(mean((y - p_marg)^2, na.rm = TRUE))
  )
}

# Closed-form posterior P_crit at 95% ceiling: P_crit = K_eff * (0.95 - alpha) / 0.05
# Evaluated at covariate mean (Z = 0 -> K_eff = exp(lnKbase)) per crop
extract_pcrit_crop <- function(mod, q_target = 0.95) {
  draws <- as_draws_df(mod)
  crops <- levels(mod$data$crop)
  out <- lapply(crops, function(cr) {
    a_col <- paste0("b_alpha_crop", cr)
    k_col <- paste0("b_lnKbase_crop", cr)
    if (!(a_col %in% names(draws) && k_col %in% names(draws))) return(NULL)
    alpha_d <- plogis(draws[[a_col]])
    k_d     <- exp(draws[[k_col]])
    # If alpha >= q_target, crop reaches q_target even as STP -> 0 (P_crit = 0)
    pc_d <- pmax(0, k_d * (q_target - alpha_d) / (1 - q_target))
    data.frame(
      crop = cr,
      alpha_med = median(alpha_d),
      alpha_l95 = quantile(alpha_d, 0.025),
      alpha_u95 = quantile(alpha_d, 0.975),
      Kbase_med = median(k_d),
      Kbase_l95 = quantile(k_d, 0.025),
      Kbase_u95 = quantile(k_d, 0.975),
      Pcrit95_med = median(pc_d),
      Pcrit95_l95 = quantile(pc_d, 0.025),
      Pcrit95_u95 = quantile(pc_d, 0.975),
      stringsAsFactors = FALSE
    )
  })
  bind_rows(out)
}

fit_and_harvest <- function(name, formula, data, prior, resp_col, stp_col = NULL, is_nl = TRUE) {
  cat(sprintf("\n--- Fitting %s (n=%d) ---\n", name, nrow(data)))
  args <- list(
    formula = formula,
    data    = data,
    prior   = prior,
    family  = gaussian(),
    backend = brms_backend,
    chains  = chains_n,
    cores   = chains_n,
    iter    = iter_n,
    warmup  = warmup_n,
    seed    = 2026,
    control = list(adapt_delta = 0.95, max_treedepth = 12),
    file    = file.path(mod_dir, name),
    file_refit = "on_change"
  )
  if (brms_backend == "cmdstanr" && threads_n > 1L) {
    args$threads <- threading(threads_n)
  }
  mod <- do.call(brm, args)

  loo_obj <- loo(mod, cores = min(4L, avail_cores))
  diag_df <- get_diagnostics(mod, loo_obj)
  diag_df$model <- name
  print(diag_df)

  r2_pair <- list(
    conditional = bayes_R2(mod),
    marginal    = bayes_R2(mod, re_formula = NA)
  )
  rmse_pair <- get_rmse_pair(mod, data[[resp_col]])
  fixed_tbl <- summary(mod)$fixed

  ce_df <- NULL
  if (!is.null(stp_col)) {
    # Evaluate curves over realistic 1st-99th percentile STP range (no wild extrapolation!)
    stp_q99 <- quantile(data[[stp_col]], 0.99, na.rm = TRUE)
    ce_obj <- conditional_effects(
      mod,
      effects = paste0(stp_col, ":crop"),
      int_conditions = setNames(list(seq(0.05, stp_q99, length.out = 80)), stp_col),
      re_formula = NA
    )
    ce_df <- ce_obj[[1]]
  }

  pcrit_df <- if (is_nl) extract_pcrit_crop(mod, 0.95) else NULL

  # Posterior predictive summary (mean & SD of yrep vs observed y)
  yrep_sub <- posterior_predict(mod, ndraws = 200)
  ppc_df <- data.frame(
    obs_mean = mean(data[[resp_col]]),
    obs_sd   = sd(data[[resp_col]]),
    rep_mean = mean(rowMeans(yrep_sub)),
    rep_sd   = mean(apply(yrep_sub, 1, sd)),
    cov_95   = mean(data[[resp_col]] >= apply(yrep_sub, 2, quantile, 0.025) &
                    data[[resp_col]] <= apply(yrep_sub, 2, quantile, 0.975))
  )

  rm(mod); gc()
  list(
    loo = loo_obj,
    diagnostics = diag_df,
    r2 = r2_pair,
    rmse = rmse_pair,
    fixed = fixed_tbl,
    ce = ce_df,
    pcrit = pcrit_df,
    ppc = ppc_df
  )
}

# ------------------------------------------------------------------------------
# 5. FIT ALL 12 CORE MODELS (6 YIELD + 6 STRICT WHOLE-PLANT P-UPTAKE)
# ------------------------------------------------------------------------------
cat("\n==================== PHASE 1: YIELD MODELS ====================\n")
res_Y <- list(
  base_co2 = fit_and_harvest("clean_base_yield_co2", f_Y_base_co2, d_Y, priors_base_Y, "annual_yield_mp_DM", NULL, FALSE),
  base_aae = fit_and_harvest("clean_base_yield_aae", f_Y_base_aae, d_Y, priors_base_Y, "annual_yield_mp_DM", NULL, FALSE),
  null_co2 = fit_and_harvest("clean_null_yield_co2", f_Y_null_co2, d_Y, make_nl_priors_Y("co2"), "annual_yield_mp_DM", "soil_0_20_P_CO2", TRUE),
  heur_co2 = fit_and_harvest("clean_heur_yield_co2", f_Y_heur_co2, d_Y, make_nl_priors_Y("co2", heur_betas), "annual_yield_mp_DM", "soil_0_20_P_CO2", TRUE),
  heur_aae = fit_and_harvest("clean_heur_yield_aae", f_Y_heur_aae, d_Y, make_nl_priors_Y("aae", heur_betas), "annual_yield_mp_DM", "soil_0_20_P_AAE10", TRUE),
  mech_co2 = fit_and_harvest("clean_mech_yield_co2", f_Y_mech_co2, d_Y, make_nl_priors_Y("co2", mech_betas), "annual_yield_mp_DM", "soil_0_20_P_CO2", TRUE)
)

comp_Y <- loo_compare(lapply(res_Y, `[[`, "loo"))
comp_Y_df <- as.data.frame(comp_Y)
comp_Y_df$model <- rownames(comp_Y_df)

cat("\n==================== PHASE 2: STRICT P-UPTAKE MODELS ====================\n")
res_U <- list(
  base_co2 = fit_and_harvest("clean_base_uptake_co2", f_U_base_co2, d_U, priors_base_U, "annual_P_uptake", NULL, FALSE),
  base_aae = fit_and_harvest("clean_base_uptake_aae", f_U_base_aae, d_U, priors_base_U, "annual_P_uptake", NULL, FALSE),
  null_co2 = fit_and_harvest("clean_null_uptake_co2", f_U_null_co2, d_U, make_nl_priors_U("co2"), "annual_P_uptake", "soil_0_20_P_CO2", TRUE),
  heur_co2 = fit_and_harvest("clean_heur_uptake_co2", f_U_heur_co2, d_U, make_nl_priors_U("co2", heur_betas), "annual_P_uptake", "soil_0_20_P_CO2", TRUE),
  heur_aae = fit_and_harvest("clean_heur_uptake_aae", f_U_heur_aae, d_U, make_nl_priors_U("aae", heur_betas), "annual_P_uptake", "soil_0_20_P_AAE10", TRUE),
  mech_co2 = fit_and_harvest("clean_mech_uptake_co2", f_U_mech_co2, d_U, make_nl_priors_U("co2", mech_betas), "annual_P_uptake", "soil_0_20_P_CO2", TRUE)
)

comp_U <- loo_compare(lapply(res_U, `[[`, "loo"))
comp_U_df <- as.data.frame(comp_U)
comp_U_df$model <- rownames(comp_U_df)

# Save Phase 1 & 2 payload immediately (before LOSO-CV) so full results are safe!
export_payload <- list(
  meta = list(
    generated_at = Sys.time(),
    n_Y = nrow(d_Y), n_U = nrow(d_U),
    sites = levels(d_Y$site), crops = levels(d_Y$crop),
    backend = brms_backend
  ),
  yield = list(
    comparison  = comp_Y_df,
    diagnostics = bind_rows(lapply(res_Y, `[[`, "diagnostics")),
    ppc         = bind_rows(lapply(names(res_Y), function(nm) mutate(res_Y[[nm]]$ppc, model = nm))),
    plot_data   = lapply(res_Y, `[[`, "ce"),
    parameters  = lapply(res_Y, `[[`, "fixed"),
    pcrit       = bind_rows(lapply(c("null_co2", "heur_co2", "heur_aae", "mech_co2"),
                                   function(nm) mutate(res_Y[[nm]]$pcrit, model = nm))),
    r2          = lapply(res_Y, `[[`, "r2"),
    rmse        = lapply(res_Y, `[[`, "rmse")
  ),
  uptake = list(
    comparison  = comp_U_df,
    diagnostics = bind_rows(lapply(res_U, `[[`, "diagnostics")),
    ppc         = bind_rows(lapply(names(res_U), function(nm) mutate(res_U[[nm]]$ppc, model = nm))),
    plot_data   = lapply(res_U, `[[`, "ce"),
    parameters  = lapply(res_U, `[[`, "fixed"),
    pcrit       = bind_rows(lapply(c("null_co2", "heur_co2", "heur_aae", "mech_co2"),
                                   function(nm) mutate(res_U[[nm]]$pcrit, model = nm))),
    r2          = lapply(res_U, `[[`, "r2"),
    rmse        = lapply(res_U, `[[`, "rmse")
  )
)

saveRDS(export_payload, file.path(data_dir, "cluster_results.rds"))
cat("\nSAVED data/cluster_results.rds successfully!\n")
print(export_payload$yield$comparison)
print(export_payload$yield$diagnostics)
print(export_payload$uptake$comparison)
print(export_payload$uptake$diagnostics)

# ------------------------------------------------------------------------------
# 6. PHASE 3: 5-FOLD LEAVE-ONE-SITE-OUT CROSS-VALIDATION (LOSO-CV)
#    True test of generalization to UNSEEN FIELD SITES (re_formula = NA)!
#    Includes leak-free within-fold Q(I) PTF refitting for z_ln_inv_b.
# ------------------------------------------------------------------------------
RUN_LOSO <- tolower(Sys.getenv("RUN_LOSO", "true")) != "false"
if (RUN_LOSO) {
  cat("\n==================== PHASE 3: 5-FOLD LOSO-CV ====================\n")
  loso_dir <- file.path(mod_dir, "loso")
  if (!dir.exists(loso_dir)) dir.create(loso_dir, recursive = TRUE)

  # Helper to refit Q(I) PTF strictly on training sites (zero leakage into held-out site!)
  add_leakfree_inv_b <- function(train_df, test_df, held_site) {
    soil_tr <- d_soil %>% filter(site != held_site)
    # Re-standardize soil covariates strictly using training-site mean/SD
    mu_c <- mean(log(soil_tr$clay_clean)); sd_c <- sd(log(soil_tr$clay_clean))
    mu_p <- mean(soil_tr$pH_clean);        sd_p <- sd(soil_tr$pH_clean)
    mu_o <- mean(log(soil_tr$Corg_clean)); sd_o <- sd(log(soil_tr$Corg_clean))
    mu_a <- mean(log(soil_tr$Ca_clean));   sd_a <- sd(log(soil_tr$Ca_clean))

    std_soil <- function(df) {
      df %>% mutate(
        z_c_f = (log(clay_clean) - mu_c) / sd_c,
        z_p_f = (pH_clean - mu_p) / sd_p,
        z_o_f = (log(Corg_clean) - mu_o) / sd_o,
        z_a_f = (log(Ca_clean) - mu_a) / sd_a
      )
    }
    soil_tr <- std_soil(soil_tr)
    m_qi <- lmer(ln_Q ~ ln_I * (z_c_f + z_p_f + z_o_f + z_a_f) + (1 | site:plot_nr), data = soil_tr)
    cf <- fixef(m_qi)
    gcf <- function(nm) if (nm %in% names(cf)) unname(cf[nm]) else 0
    gint <- function(v1, v2) {
      n1 <- paste0(v1, ":", v2); n2 <- paste0(v2, ":", v1)
      if (n1 %in% names(cf)) return(unname(cf[n1]))
      if (n2 %in% names(cf)) return(unname(cf[n2]))
      0
    }
    pred_invb <- function(df) {
      df2 <- std_soil(df)
      inv_n <- pmax(0.05, gcf("ln_I") + gint("ln_I", "z_c_f") * df2$z_c_f + gint("ln_I", "z_p_f") * df2$z_p_f +
                          gint("ln_I", "z_o_f") * df2$z_o_f + gint("ln_I", "z_a_f") * df2$z_a_f)
      ln_Kf <- gcf("(Intercept)") + gcf("z_c_f") * df2$z_c_f + gcf("z_p_f") * df2$z_p_f +
               gcf("z_o_f") * df2$z_o_f + gcf("z_a_f") * df2$z_a_f
      b_val <- exp(ln_Kf) * inv_n * (df2$soil_0_20_P_CO2^(inv_n - 1))
      log(1 / b_val)
    }
    tr_ln <- pred_invb(train_df)
    te_ln <- pred_invb(test_df)
    mu_b <- mean(tr_ln); sd_b <- sd(tr_ln)
    train_df$z_ln_inv_b <- (tr_ln - mu_b) / sd_b
    test_df$z_ln_inv_b  <- (te_ln - mu_b) / sd_b
    list(train = train_df, test = test_df)
  }

  run_loso_suite <- function(df_all, resp_col, tag, specs) {
    sites <- levels(df_all$site)
    all_preds <- list()

    for (s in sites) {
      cat(sprintf("\n>>> LOSO [%s] holding out site: %s\n", tag, s))
      tr_raw <- df_all %>% filter(site != s) %>% droplevels()
      te_raw <- df_all %>% filter(site == s) %>% droplevels()

      # Refit Q(I) PTF leak-free on the 4 training sites
      lf <- add_leakfree_inv_b(tr_raw, te_raw, s)
      tr <- lf$train
      te <- lf$test

      # Keep only test rows whose crop appeared in the 4 training sites
      te <- te %>% filter(as.character(crop) %in% levels(tr$crop)) %>% droplevels()
      if (nrow(te) == 0) next

      for (m_name in names(specs)) {
        sp <- specs[[m_name]]
        fname <- file.path(loso_dir, paste0("loso_", tag, "_", m_name, "_", s))
        args <- list(
          formula = sp$formula,
          data    = tr,
          prior   = sp$prior,
          family  = gaussian(),
          backend = brms_backend,
          chains  = chains_n,
          cores   = chains_n,
          iter    = 2000L,
          warmup  = 800L,
          seed    = 2026,
          control = list(adapt_delta = 0.95, max_treedepth = 12),
          file    = fname,
          file_refit = "on_change"
        )
        if (brms_backend == "cmdstanr" && threads_n > 1L) args$threads <- threading(threads_n)
        mod <- do.call(brm, args)

        # Population-level (unseen site!) prediction & log-likelihood
        p_hat <- fitted(mod, newdata = te, re_formula = NA)[, "Estimate"]
        ll_mat <- log_lik(mod, newdata = te, re_formula = NA)
        # Log-pointwise predictive density per held-out observation
        lpd_i <- apply(ll_mat, 2, function(x) { m <- max(x); m + log(mean(exp(x - m))) })

        all_preds[[length(all_preds) + 1]] <- data.frame(
          response = tag,
          model    = m_name,
          site     = s,
          plot_nr  = te$plot_nr,
          year     = te$year,
          crop     = as.character(te$crop),
          obs      = te[[resp_col]],
          pred     = p_hat,
          lpd      = lpd_i,
          stringsAsFactors = FALSE
        )
        rm(mod); gc()
      }
    }

    pred_df <- bind_rows(all_preds)
    summary_df <- pred_df %>%
      group_by(response, model) %>%
      summarise(
        n_obs     = n(),
        LOSO_RMSE = sqrt(mean((obs - pred)^2, na.rm = TRUE)),
        LOSO_MAE  = mean(abs(obs - pred), na.rm = TRUE),
        LOSO_R2   = 1 - sum((obs - pred)^2, na.rm = TRUE) / sum((obs - mean(obs, na.rm = TRUE))^2, na.rm = TRUE),
        LOSO_ELPD = sum(lpd, na.rm = TRUE),
        .groups = "drop"
      ) %>%
      arrange(desc(LOSO_ELPD))

    list(predictions = pred_df, summary = summary_df)
  }

  specs_Y <- list(
    base_co2 = list(formula = f_Y_base_co2, prior = priors_base_Y),
    base_aae = list(formula = f_Y_base_aae, prior = priors_base_Y),
    null_co2 = list(formula = f_Y_null_co2, prior = make_nl_priors_Y("co2")),
    heur_co2 = list(formula = f_Y_heur_co2, prior = make_nl_priors_Y("co2", heur_betas)),
    heur_aae = list(formula = f_Y_heur_aae, prior = make_nl_priors_Y("aae", heur_betas)),
    mech_co2 = list(formula = f_Y_mech_co2, prior = make_nl_priors_Y("co2", mech_betas))
  )

  specs_U <- list(
    base_co2 = list(formula = f_U_base_co2, prior = priors_base_U),
    base_aae = list(formula = f_U_base_aae, prior = priors_base_U),
    null_co2 = list(formula = f_U_null_co2, prior = make_nl_priors_U("co2")),
    heur_co2 = list(formula = f_U_heur_co2, prior = make_nl_priors_U("co2", heur_betas)),
    heur_aae = list(formula = f_U_heur_aae, prior = make_nl_priors_U("aae", heur_betas)),
    mech_co2 = list(formula = f_U_mech_co2, prior = make_nl_priors_U("co2", mech_betas))
  )

  loso_Y <- run_loso_suite(d_Y, "annual_yield_mp_DM", "yield", specs_Y)
  loso_U <- run_loso_suite(d_U, "annual_P_uptake",    "uptake", specs_U)

  saveRDS(list(yield = loso_Y, uptake = loso_U), file.path(data_dir, "loso_results.rds"))
  cat("\nSAVED data/loso_results.rds successfully!\n")
  print(loso_Y$summary)
  print(loso_U$summary)
}

cat("\nALL CLUSTER TASKS COMPLETE.\n")
