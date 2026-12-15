# ==============================================================================
# Clean, Fair Bayesian Model Suite (Yield & Strict Whole-Plant P-Uptake)
# + Point-wise PSIS-LOO + 5-Fold Leave-One-Site-Out CV (LOSO-CV)
# ==============================================================================
# Prerequisite: run `Rscript notebooks/build_clean_data.R` first to create
#   data/D_agro_clean.rds and data/D_soil_QI_clean.rds.
#
# Run on OnDemand cluster (e.g. 16 cores / 64 GB RAM) from repo root:
#   Rscript notebooks/cluster_bayesian_offload.R
# Optional env overrides:
#   N_CORES=16 N_WORKERS=4 RUN_LOSO=true Rscript notebooks/cluster_bayesian_offload.R
# ==============================================================================

# Prevent BLAS/OpenMP thread contention inside forked mclapply workers
Sys.setenv(
  OMP_NUM_THREADS      = "1",
  OPENBLAS_NUM_THREADS = "1",
  MKL_NUM_THREADS      = "1",
  VECLIB_MAXIMUM_THREADS = "1"
)

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(brms)
  library(loo)
  library(lme4)
  library(parallel)
})

# Auto-detect cmdstanr vs rstan backend
use_cmdstan <- requireNamespace("cmdstanr", quietly = TRUE) &&
               !is.null(tryCatch(cmdstanr::cmdstan_version(), error = function(e) NULL))
brms_backend <- if (use_cmdstan) "cmdstanr" else "rstan"
cat("Using brms backend:", brms_backend, "\n")

# Resolve paths cleanly from either repo root or notebooks/
# Use dedicated models_hill/ directory so old pre-Hill fits in models_clean/ are never accidentally reloaded!
root_dir     <- if (file.exists("data/D_agro_clean.rds")) "." else ".."
data_dir     <- file.path(root_dir, "data")
mod_dir      <- file.path(root_dir, "models_hill")
stan_bin_dir <- file.path(mod_dir, "stan_bins")
status_dir   <- file.path(mod_dir, ".status")
if (!dir.exists(mod_dir))      dir.create(mod_dir, recursive = TRUE)
if (!dir.exists(stan_bin_dir)) dir.create(stan_bin_dir, recursive = TRUE)
if (!dir.exists(status_dir))   dir.create(status_dir, recursive = TRUE)

# Clean ASCII progress bar helper (safe across parallel forked workers via filesystem markers)
render_pbar <- function(done, total, t_start, label, width = 24L) {
  pct <- min(1, max(0, done / max(1, total)))
  filled <- as.integer(round(pct * width))
  bar <- paste0("[", paste(rep("#", filled), collapse = ""),
                paste(rep("-", width - filled), collapse = ""), "]")
  elap <- as.numeric(difftime(Sys.time(), t_start, units = "mins"))
  eta_str <- if (done > 0 && done < total) {
    sprintf("ETA ~%.1f min", elap * (total - done) / done)
  } else if (done >= total) {
    "COMPLETE"
  } else {
    "ETA --"
  }
  sprintf("  >>> %s %s %2d/%2d (%3.0f%%) | Elapsed: %.1f min | %s",
          label, bar, done, total, 100 * pct, elap, eta_str)
}

# SLURM-aware core detection (never oversubscribe host cores inside a cgroup!)
detect_slurm_cores <- function() {
  for (ev in c("N_CORES", "SLURM_CPUS_PER_TASK", "SLURM_NTASKS")) {
    v <- suppressWarnings(as.integer(Sys.getenv(ev, "")))
    if (!is.na(v) && v >= 1L) return(v)
  }
  sjn <- Sys.getenv("SLURM_JOB_CPUS_PER_NODE", "")
  if (nzchar(sjn)) {
    v <- suppressWarnings(as.integer(sub("\\(.*", "", sjn)))
    if (!is.na(v) && v >= 1L) return(v)
  }
  d <- parallel::detectCores(logical = FALSE)
  if (is.na(d) || d < 1L) 4L else as.integer(d)
}

avail_cores <- detect_slurm_cores()
chains_n    <- 4L
# Model-level parallelism (n_workers x 4 chains) scales near-linearly (~3.8x on 16 cores)
# and avoids within-chain reduce_sum TBB synchronization overhead on N ~ 3,400 rows.
nw_env      <- suppressWarnings(as.integer(Sys.getenv("N_WORKERS", "")))
n_workers   <- if (!is.na(nw_env) && nw_env >= 1L) {
  nw_env
} else {
  max(1L, min(14L, floor(avail_cores / chains_n)))
}
if (.Platform$OS.type == "windows") n_workers <- 1L
threads_n   <- max(1L, floor(avail_cores / (n_workers * chains_n)))
iter_n      <- 2000L
warmup_n    <- 1000L
loso_iter_n <- 1500L
loso_warm_n <- 750L

cat(sprintf(
  "Compute config: %d allocated cores -> %d parallel model workers x %d chains x %d threads/chain (core: %d/%d iter | LOSO: %d/%d iter)\n",
  avail_cores, n_workers, chains_n, threads_n, iter_n, warmup_n, loso_iter_n, loso_warm_n
))
flush.console()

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

# Single vectorized lnK linear predictor + shared Hill/smooth-Liebig curvature gamma = exp(lnGamma)
#   normal(0, 0.5) on all standardized z_* covariates inside lnK
#   normal(-0.5, 1.5) [CO2] or normal(3.5, 1.5) [AAE10] on crop* intercepts inside lnK
#   normal(0, 0.5) on lnGamma -> prior median gamma = 1.0 (Michaelis-Menten), 95% CI [0.37, 2.72]
make_nl_priors_Y <- function(stp_type = c("co2", "aae"), has_covs = TRUE, crops = levels(d_Y$crop)) {
  stp_type <- match.arg(stp_type)
  lnk_str <- if (stp_type == "co2") "normal(-0.5, 1.5)" else "normal(3.5, 1.5)"
  pr <- c(
    prior(normal(100, 80), nlpar = "A", lb = 0),
    prior(normal(0.5, 1.5), nlpar = "alpha"),
    prior(normal(0.0, 0.5), nlpar = "lnGamma"),
    prior(exponential(0.1), class = "sd", nlpar = "A"),
    prior(normal(2.0, 1.5), class = "b", dpar = "sigma")
  )
  if (has_covs) {
    pr <- c(pr, prior(normal(0, 0.5), class = "b", nlpar = "lnK"))
    for (cr in crops) {
      pr <- c(pr, set_prior(lnk_str, class = "b", coef = paste0("crop", cr), nlpar = "lnK"))
    }
  } else {
    pr <- c(pr, set_prior(lnk_str, class = "b", nlpar = "lnK"))
  }
  pr
}

make_nl_priors_U <- function(stp_type = c("co2", "aae"), has_covs = TRUE, crops = levels(d_U$crop)) {
  stp_type <- match.arg(stp_type)
  lnk_str <- if (stp_type == "co2") "normal(-0.5, 1.5)" else "normal(3.5, 1.5)"
  pr <- c(
    prior(normal(35, 25), nlpar = "Vmax", lb = 0),
    prior(normal(0.0, 1.5), nlpar = "alpha"),
    prior(normal(0.0, 0.5), nlpar = "lnGamma"),
    prior(exponential(0.2), class = "sd", nlpar = "Vmax"),
    prior(normal(1.5, 1.5), class = "b", dpar = "sigma")
  )
  if (has_covs) {
    pr <- c(pr, prior(normal(0, 0.5), class = "b", nlpar = "lnK"))
    for (cr in crops) {
      pr <- c(pr, set_prior(lnk_str, class = "b", coef = paste0("crop", cr), nlpar = "lnK"))
    }
  } else {
    pr <- c(pr, set_prior(lnk_str, class = "b", nlpar = "lnK"))
  }
  pr
}

# ------------------------------------------------------------------------------
# 3. MODEL FORMULAS (100% Symmetric, Fair Hill Curvature & Unconfounded b(I_ref))
# ------------------------------------------------------------------------------
# Hill / smooth-Liebig generalization of Michaelis-Menten (collapses to exact MM at gamma=1):
#   mu = A * (1 - 1 / ((1 + exp(alpha)) * (1 + exp(exp(lnGamma) * (log(STP) - lnK)))))
# Every nonlinear model shares the exact same free curvature exponent gamma = exp(lnGamma)
# AND mechanistic models use fixed-intensity intrinsic buffers b(I_ref = 0.5 mg P/kg)
# so soil buffering cannot hijack curve steepness!

f_Y_base_co2 <- bf(annual_yield_mp_DM ~ Y_ref_DM * Class_CO2 + (1 | site/year_f), sigma ~ crop - 1)
f_Y_base_aae <- bf(annual_yield_mp_DM ~ Y_ref_DM * Class_AAE + (1 | site/year_f), sigma ~ crop - 1)

f_Y_null_co2 <- bf(
  annual_yield_mp_DM ~ A * (1 - 1 / ((1 + exp(alpha)) * (1 + exp(exp(lnGamma) * (log(soil_0_20_P_CO2) - lnK))))),
  A       ~ crop - 1 + (1 | site/year_f),
  alpha   ~ crop - 1,
  lnK     ~ crop - 1,
  lnGamma ~ 1,
  sigma   ~ crop - 1,
  nl = TRUE
)

f_Y_heur_co2 <- bf(
  annual_yield_mp_DM ~ A * (1 - 1 / ((1 + exp(alpha)) * (1 + exp(exp(lnGamma) * (log(soil_0_20_P_CO2) - lnK))))),
  A       ~ crop - 1 + (1 | site/year_f),
  alpha   ~ crop - 1,
  lnK     ~ crop - 1 + z_pH + z_ln_clay + z_ln_Corg + z_ln_Ca + z_fert_N + z_juv_temp + z_juv_prec,
  lnGamma ~ 1,
  sigma   ~ crop - 1,
  nl = TRUE
)

f_Y_heur_aae <- bf(
  annual_yield_mp_DM ~ A * (1 - 1 / ((1 + exp(alpha)) * (1 + exp(exp(lnGamma) * (log(soil_0_20_P_AAE10) - lnK))))),
  A       ~ crop - 1 + (1 | site/year_f),
  alpha   ~ crop - 1,
  lnK     ~ crop - 1 + z_pH + z_ln_clay + z_ln_Corg + z_ln_Ca + z_fert_N + z_juv_temp + z_juv_prec,
  lnGamma ~ 1,
  sigma   ~ crop - 1,
  nl = TRUE
)

f_Y_mech_co2 <- bf(
  annual_yield_mp_DM ~ A * (1 - 1 / ((1 + exp(alpha)) * (1 + exp(exp(lnGamma) * (log(soil_0_20_P_CO2) - lnK))))),
  A       ~ crop - 1 + (1 | site/year_f),
  alpha   ~ crop - 1,
  lnK     ~ crop - 1 + z_ln_inv_b_ref + z_ln_k_site + z_fert_N + z_juv_temp + z_juv_prec,
  lnGamma ~ 1,
  sigma   ~ crop - 1,
  nl = TRUE
)

# AAE10-free isotopic sensitivity model: Demaria (2013) IEK buffer evaluated at fixed I_ref = 0.5 mg P/kg
f_Y_mech_iek <- bf(
  annual_yield_mp_DM ~ A * (1 - 1 / ((1 + exp(alpha)) * (1 + exp(exp(lnGamma) * (log(soil_0_20_P_CO2) - lnK))))),
  A       ~ crop - 1 + (1 | site/year_f),
  alpha   ~ crop - 1,
  lnK     ~ crop - 1 + z_ln_inv_b_iek_ref + z_ln_k_site + z_fert_N + z_juv_temp + z_juv_prec,
  lnGamma ~ 1,
  sigma   ~ crop - 1,
  nl = TRUE
)

# Uptake formulas (strict whole-plant kg P/ha, identical symmetric covariate sets!)
f_U_base_co2 <- bf(annual_P_uptake ~ P_up_norm * Class_CO2 + (1 | site/year_f), sigma ~ crop - 1)
f_U_base_aae <- bf(annual_P_uptake ~ P_up_norm * Class_AAE + (1 | site/year_f), sigma ~ crop - 1)

f_U_null_co2 <- bf(
  annual_P_uptake ~ Vmax * (1 - 1 / ((1 + exp(alpha)) * (1 + exp(exp(lnGamma) * (log(soil_0_20_P_CO2) - lnK))))),
  Vmax    ~ crop - 1 + (1 | site/year_f),
  alpha   ~ crop - 1,
  lnK     ~ crop - 1,
  lnGamma ~ 1,
  sigma   ~ crop - 1,
  nl = TRUE
)

f_U_heur_co2 <- bf(
  annual_P_uptake ~ Vmax * (1 - 1 / ((1 + exp(alpha)) * (1 + exp(exp(lnGamma) * (log(soil_0_20_P_CO2) - lnK))))),
  Vmax    ~ crop - 1 + (1 | site/year_f),
  alpha   ~ crop - 1,
  lnK     ~ crop - 1 + z_pH + z_ln_clay + z_ln_Corg + z_ln_Ca + z_fert_N + z_juv_temp + z_juv_prec,
  lnGamma ~ 1,
  sigma   ~ crop - 1,
  nl = TRUE
)

f_U_heur_aae <- bf(
  annual_P_uptake ~ Vmax * (1 - 1 / ((1 + exp(alpha)) * (1 + exp(exp(lnGamma) * (log(soil_0_20_P_AAE10) - lnK))))),
  Vmax    ~ crop - 1 + (1 | site/year_f),
  alpha   ~ crop - 1,
  lnK     ~ crop - 1 + z_pH + z_ln_clay + z_ln_Corg + z_ln_Ca + z_fert_N + z_juv_temp + z_juv_prec,
  lnGamma ~ 1,
  sigma   ~ crop - 1,
  nl = TRUE
)

f_U_mech_co2 <- bf(
  annual_P_uptake ~ Vmax * (1 - 1 / ((1 + exp(alpha)) * (1 + exp(exp(lnGamma) * (log(soil_0_20_P_CO2) - lnK))))),
  Vmax    ~ crop - 1 + (1 | site/year_f),
  alpha   ~ crop - 1,
  lnK     ~ crop - 1 + z_ln_inv_b_ref + z_ln_k_site + z_fert_N + z_juv_temp + z_juv_prec,
  lnGamma ~ 1,
  sigma   ~ crop - 1,
  nl = TRUE
)

f_U_mech_iek <- bf(
  annual_P_uptake ~ Vmax * (1 - 1 / ((1 + exp(alpha)) * (1 + exp(exp(lnGamma) * (log(soil_0_20_P_CO2) - lnK))))),
  Vmax    ~ crop - 1 + (1 | site/year_f),
  alpha   ~ crop - 1,
  lnK     ~ crop - 1 + z_ln_inv_b_iek_ref + z_ln_k_site + z_fert_N + z_juv_temp + z_juv_prec,
  lnGamma ~ 1,
  sigma   ~ crop - 1,
  nl = TRUE
)

# ------------------------------------------------------------------------------
# 4. HELPER FUNCTIONS: SMART INIT, FITTING, DIAGNOSTICS, P_CRIT, CURVES
# ------------------------------------------------------------------------------
# Smart chain initialization starting near crop medians (eliminates -500,000 initial
# log-posterior shock from b_A ~ 1 vs SugarBeet ~ 184 dt/ha!).
make_smart_inits <- function(formula, data, prior, resp_col, stp_col = NULL, is_nl = TRUE, n_chains = chains_n) {
  if (!is_nl) return(0.1)
  sd_obj <- make_standata(formula, data = data, prior = prior, family = gaussian())
  is_Y <- (resp_col == "annual_yield_mp_DM")
  crops <- levels(data$crop)
  c_med <- sapply(crops, function(cr) median(data[[resp_col]][data$crop == cr], na.rm = TRUE))
  c_sd  <- sapply(crops, function(cr) sd(data[[resp_col]][data$crop == cr], na.rm = TRUE))
  c_med[!is.finite(c_med) | c_med <= 0] <- if (is_Y) 60 else 25
  c_sd[!is.finite(c_sd) | c_sd <= 0]    <- if (is_Y) 15 else 8
  lnk0 <- if (!is.null(stp_col) && grepl("AAE10", stp_col)) 3.5 else -0.5
  a0   <- if (is_Y) 0.5 else 0.0

  lapply(seq_len(n_chains), function(cid) {
    set.seed(2026L + cid)
    ceil_vec <- pmax(1.0, as.numeric(c_med) * exp(rnorm(length(crops), 0, 0.05)))
    lnk_vec  <- c(rep(lnk0, length(crops)) + rnorm(length(crops), 0, 0.15),
                  rnorm(max(0L, sd_obj$K_lnK - length(crops)), 0, 0.05))
    init_i <- list(
      b_alpha   = rep(a0, sd_obj$K_alpha) + rnorm(sd_obj$K_alpha, 0, 0.15),
      b_lnK     = lnk_vec,
      b_lnGamma = array(rnorm(1, 0.2, 0.05), dim = 1),
      b_sigma   = log(pmax(1.0, 0.35 * as.numeric(c_sd))) + rnorm(sd_obj$K_sigma, 0, 0.05),
      sd_1      = array(pmax(0.5, 0.05 * mean(c_med)) * exp(rnorm(1, 0, 0.1)), dim = 1),
      sd_2      = array(pmax(1.0, 0.15 * mean(c_med)) * exp(rnorm(1, 0, 0.1)), dim = 1),
      z_1       = matrix(rnorm(sd_obj$N_1, 0, 0.05), nrow = 1, ncol = sd_obj$N_1),
      z_2       = matrix(rnorm(sd_obj$N_2, 0, 0.05), nrow = 1, ncol = sd_obj$N_2)
    )
    if (is_Y) {
      init_i$b_A <- ceil_vec
    } else {
      init_i$b_Vmax <- ceil_vec
    }
    init_i
  })
}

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

# Closed-form posterior Hill P_crit at 95% ceiling:
#   P_crit = K_eff * (max(0, (0.95 - alpha) / 0.05))^(1 / gamma)
# Evaluated at covariate mean (Z = 0 -> K_eff = exp(lnK_crop)) per crop
extract_pcrit_crop <- function(mod, q_target = 0.95) {
  draws <- as_draws_df(mod)
  crops <- levels(mod$data$crop)
  gamma_d <- if ("b_lnGamma_Intercept" %in% names(draws)) exp(draws[["b_lnGamma_Intercept"]]) else rep(1.0, nrow(draws))
  out <- lapply(crops, function(cr) {
    a_col <- paste0("b_alpha_crop", cr)
    k_col <- paste0("b_lnK_crop", cr)
    if (!(a_col %in% names(draws) && k_col %in% names(draws))) return(NULL)
    alpha_d <- plogis(draws[[a_col]])
    k_d     <- exp(draws[[k_col]])
    # If alpha >= q_target, crop reaches q_target even as STP -> 0 (P_crit = 0)
    ratio_d <- pmax(0, (q_target - alpha_d) / (1 - q_target))
    pc_d <- ifelse(ratio_d <= 0, 0, k_d * (ratio_d^(1 / gamma_d)))
    data.frame(
      crop = cr,
      alpha_med = median(alpha_d),
      alpha_l95 = quantile(alpha_d, 0.025),
      alpha_u95 = quantile(alpha_d, 0.975),
      Kbase_med = median(k_d),
      Kbase_l95 = quantile(k_d, 0.025),
      Kbase_u95 = quantile(k_d, 0.975),
      gamma_med = median(gamma_d),
      gamma_l95 = quantile(gamma_d, 0.025),
      gamma_u95 = quantile(gamma_d, 0.975),
      Pcrit95_med = median(pc_d),
      Pcrit95_l95 = quantile(pc_d, 0.025),
      Pcrit95_u95 = quantile(pc_d, 0.975),
      stringsAsFactors = FALSE
    )
  })
  bind_rows(out)
}

fit_and_harvest <- function(name, formula, data, prior, resp_col, stp_col = NULL, is_nl = TRUE) {
  t0 <- Sys.time()
  cat(sprintf("[%s] START %s (n=%d, %d chains x %d threads)\n",
              format(t0, "%H:%M:%S"), name, nrow(data), chains_n, threads_n))
  flush.console()

  # Isolated per-model Stan binary directory: 100% prevents parallel g++ collisions
  # AND lets Phase 3 LOSO-CV reuse the compiled executable with zero recompilation!
  this_stan_dir <- file.path(stan_bin_dir, name)
  if (!dir.exists(this_stan_dir)) dir.create(this_stan_dir, recursive = TRUE)
  if (brms_backend == "cmdstanr") {
    options(cmdstanr_write_stan_file_dir = this_stan_dir)
  }

  init_vals <- make_smart_inits(formula, data, prior, resp_col, stp_col, is_nl, chains_n)

  args <- list(
    formula    = formula,
    data       = data,
    prior      = prior,
    family     = gaussian(),
    backend    = brms_backend,
    chains     = chains_n,
    cores      = chains_n,
    iter       = iter_n,
    warmup     = warmup_n,
    init       = init_vals,
    seed       = 2026,
    silent     = 0,
    refresh    = 200,
    control    = list(adapt_delta = 0.95, max_treedepth = 10),
    file       = file.path(mod_dir, name),
    file_refit = "on_change"
  )
  if (brms_backend == "cmdstanr" && threads_n > 1L) {
    args$threads <- threading(threads_n)
  }
  mod <- do.call(brm, args)

  loo_obj <- loo(mod, cores = min(chains_n, avail_cores))
  diag_df <- get_diagnostics(mod, loo_obj)
  diag_df$model <- name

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

  elapsed_min <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  writeLines("done", file.path(status_dir, paste0("core_", name, ".done")))
  n_done_core <- length(list.files(status_dir, pattern = "^core_.*\\.done$"))
  cat(sprintf("[%s] DONE  %s (%.1f min | max_Rhat=%.4f | min_ESS=%d | div=%d | k>0.7=%d)\n%s\n",
              format(Sys.time(), "%H:%M:%S"), name, elapsed_min,
              diag_df$max_Rhat, diag_df$min_Bulk_ESS, diag_df$n_divergent, diag_df$n_pareto_gt07,
              render_pbar(n_done_core, 14L, t_phase_core, "CORE MODELS")))
  flush.console()

  rm(mod); gc()
  list(
    loo         = loo_obj,
    diagnostics = diag_df,
    r2          = r2_pair,
    rmse        = rmse_pair,
    fixed       = fixed_tbl,
    ce          = ce_df,
    pcrit       = pcrit_df,
    ppc         = ppc_df
  )
}

# Helper to run a list of tasks in parallel across n_workers with dynamic scheduling & strict error checks
run_parallel_tasks <- function(tasks, fn) {
  if (n_workers > 1L && length(tasks) > 1L) {
    out <- parallel::mclapply(tasks, fn, mc.cores = n_workers, mc.preschedule = FALSE)
  } else {
    out <- lapply(tasks, fn)
  }
  # Strictly catch and surface any worker errors (mclapply returns try-error objects instead of stopping)
  for (i in seq_along(out)) {
    if (is.null(out[[i]]) || inherits(out[[i]], "try-error")) {
      stop(sprintf("Parallel worker failed on task %d (%s): %s",
                   i, names(tasks)[i], as.character(out[[i]])))
    }
  }
  names(out) <- names(tasks)
  out
}

# ------------------------------------------------------------------------------
# 5. FIT ALL 14 CORE MODELS IN PARALLEL (LPT ORDER: HEAVIEST NONLINEAR FIRST!)
#    4 workers x 4 chains = 16 cores saturated dynamically across Yield & Uptake
# ------------------------------------------------------------------------------
cat(sprintf("\n==================== PHASE 1 & 2: 14 CORE MODELS (%d parallel workers) ====================\n", n_workers))
unlink(list.files(status_dir, pattern = "^core_.*\\.done$", full.names = TRUE))
t_phase_core <- Sys.time()
cat(render_pbar(0L, 14L, t_phase_core, "CORE MODELS"), "\n")
flush.console()

core_jobs <- list(
  Y_heur_co2 = list(tag = "Y", key = "heur_co2", name = "clean_heur_yield_co2",  formula = f_Y_heur_co2, data = d_Y, prior = make_nl_priors_Y("co2", TRUE),  resp = "annual_yield_mp_DM", stp = "soil_0_20_P_CO2",  nl = TRUE),
  Y_heur_aae = list(tag = "Y", key = "heur_aae", name = "clean_heur_yield_aae",  formula = f_Y_heur_aae, data = d_Y, prior = make_nl_priors_Y("aae", TRUE),  resp = "annual_yield_mp_DM", stp = "soil_0_20_P_AAE10", nl = TRUE),
  U_heur_co2 = list(tag = "U", key = "heur_co2", name = "clean_heur_uptake_co2", formula = f_U_heur_co2, data = d_U, prior = make_nl_priors_U("co2", TRUE),  resp = "annual_P_uptake",    stp = "soil_0_20_P_CO2",  nl = TRUE),
  U_heur_aae = list(tag = "U", key = "heur_aae", name = "clean_heur_uptake_aae", formula = f_U_heur_aae, data = d_U, prior = make_nl_priors_U("aae", TRUE),  resp = "annual_P_uptake",    stp = "soil_0_20_P_AAE10", nl = TRUE),
  Y_mech_co2 = list(tag = "Y", key = "mech_co2", name = "clean_mech_yield_co2",  formula = f_Y_mech_co2, data = d_Y, prior = make_nl_priors_Y("co2", TRUE),  resp = "annual_yield_mp_DM", stp = "soil_0_20_P_CO2",  nl = TRUE),
  Y_mech_iek = list(tag = "Y", key = "mech_iek", name = "clean_mech_yield_iek",  formula = f_Y_mech_iek, data = d_Y, prior = make_nl_priors_Y("co2", TRUE),  resp = "annual_yield_mp_DM", stp = "soil_0_20_P_CO2",  nl = TRUE),
  U_mech_co2 = list(tag = "U", key = "mech_co2", name = "clean_mech_uptake_co2", formula = f_U_mech_co2, data = d_U, prior = make_nl_priors_U("co2", TRUE),  resp = "annual_P_uptake",    stp = "soil_0_20_P_CO2",  nl = TRUE),
  U_mech_iek = list(tag = "U", key = "mech_iek", name = "clean_mech_uptake_iek", formula = f_U_mech_iek, data = d_U, prior = make_nl_priors_U("co2", TRUE),  resp = "annual_P_uptake",    stp = "soil_0_20_P_CO2",  nl = TRUE),
  Y_null_co2 = list(tag = "Y", key = "null_co2", name = "clean_null_yield_co2",  formula = f_Y_null_co2, data = d_Y, prior = make_nl_priors_Y("co2", FALSE), resp = "annual_yield_mp_DM", stp = "soil_0_20_P_CO2",  nl = TRUE),
  U_null_co2 = list(tag = "U", key = "null_co2", name = "clean_null_uptake_co2", formula = f_U_null_co2, data = d_U, prior = make_nl_priors_U("co2", FALSE), resp = "annual_P_uptake",    stp = "soil_0_20_P_CO2",  nl = TRUE),
  Y_base_co2 = list(tag = "Y", key = "base_co2", name = "clean_base_yield_co2",  formula = f_Y_base_co2, data = d_Y, prior = priors_base_Y,                  resp = "annual_yield_mp_DM", stp = NULL,               nl = FALSE),
  Y_base_aae = list(tag = "Y", key = "base_aae", name = "clean_base_yield_aae",  formula = f_Y_base_aae, data = d_Y, prior = priors_base_Y,                  resp = "annual_yield_mp_DM", stp = NULL,               nl = FALSE),
  U_base_co2 = list(tag = "U", key = "base_co2", name = "clean_base_uptake_co2", formula = f_U_base_co2, data = d_U, prior = priors_base_U,                  resp = "annual_P_uptake",    stp = NULL,               nl = FALSE),
  U_base_aae = list(tag = "U", key = "base_aae", name = "clean_base_uptake_aae", formula = f_U_base_aae, data = d_U, prior = priors_base_U,                  resp = "annual_P_uptake",    stp = NULL,               nl = FALSE)
)

core_res <- run_parallel_tasks(core_jobs, function(j) {
  fit_and_harvest(j$name, j$formula, j$data, j$prior, j$resp, j$stp, j$nl)
})

model_order <- c("base_co2", "base_aae", "null_co2", "heur_co2", "heur_aae", "mech_co2", "mech_iek")
res_Y <- setNames(lapply(model_order, function(k) core_res[[paste0("Y_", k)]]), model_order)
res_U <- setNames(lapply(model_order, function(k) core_res[[paste0("U_", k)]]), model_order)

# Robust named LOO comparison (immune to loo package versions that strip list names)
compare_loo_named <- function(res_list) {
  nms <- names(res_list)
  loos <- setNames(lapply(nms, function(nm) {
    lo <- res_list[[nm]]$loo
    attr(lo, "model_name") <- nm
    lo
  }), nms)
  cmp <- loo::loo_compare(x = loos)
  df <- as.data.frame(cmp)
  rn <- rownames(cmp)
  if (is.null(rn) || !all(rn %in% nms)) {
    elpd_vec <- sapply(loos, function(l) l$estimates["elpd_loo", "Estimate"])
    rn <- sapply(df$elpd_loo, function(v) nms[which.min(abs(elpd_vec - v))])
  }
  df$model <- as.character(rn)
  rownames(df) <- df$model
  df
}

comp_Y_df <- compare_loo_named(res_Y)
comp_U_df <- compare_loo_named(res_U)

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
    pcrit       = bind_rows(lapply(c("null_co2", "heur_co2", "heur_aae", "mech_co2", "mech_iek"),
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
    pcrit       = bind_rows(lapply(c("null_co2", "heur_co2", "heur_aae", "mech_co2", "mech_iek"),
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
    # Evaluate intrinsic buffer capacity strictly at FIXED reference intensity I_ref = 0.5 mg P/kg
    # so within-site P_CO2 cannot leak into b(I_ref) inside LOSO folds!
    pred_invb_ref <- function(df) {
      df2 <- std_soil(df)
      inv_n <- pmax(0.05, gcf("ln_I") + gint("ln_I", "z_c_f") * df2$z_c_f + gint("ln_I", "z_p_f") * df2$z_p_f +
                          gint("ln_I", "z_o_f") * df2$z_o_f + gint("ln_I", "z_a_f") * df2$z_a_f)
      ln_Kf <- gcf("(Intercept)") + gcf("z_c_f") * df2$z_c_f + gcf("z_p_f") * df2$z_p_f +
               gcf("z_o_f") * df2$z_o_f + gcf("z_a_f") * df2$z_a_f
      b_val <- exp(ln_Kf) * inv_n * (0.5^(inv_n - 1))
      log(1 / b_val)
    }
    tr_ln <- pred_invb_ref(train_df)
    te_ln <- pred_invb_ref(test_df)
    mu_b <- mean(tr_ln); sd_b <- sd(tr_ln)
    train_df$z_ln_inv_b_ref <- (tr_ln - mu_b) / sd_b
    test_df$z_ln_inv_b_ref  <- (te_ln - mu_b) / sd_b

    # Also re-standardize Demaria (2013) fixed-I_ref isotopic buffer strictly on training fold
    tr_iek <- log(train_df$inv_b_iek_ref)
    te_iek <- log(test_df$inv_b_iek_ref)
    mu_iek <- mean(tr_iek); sd_iek <- sd(tr_iek)
    train_df$z_ln_inv_b_iek_ref <- (tr_iek - mu_iek) / sd_iek
    test_df$z_ln_inv_b_iek_ref  <- (te_iek - mu_iek) / sd_iek

    list(train = train_df, test = test_df)
  }

  # Precompute all 5 leak-free LOSO folds ONCE per response (before forking workers!)
  build_loso_folds <- function(df_all) {
    sites <- levels(df_all$site)
    folds <- list()
    for (s in sites) {
      tr_raw <- df_all %>% filter(site != s) %>% droplevels()
      te_raw <- df_all %>% filter(site == s) %>% droplevels()
      lf <- add_leakfree_inv_b(tr_raw, te_raw, s)
      tr <- lf$train
      te <- lf$test %>% filter(as.character(crop) %in% levels(tr$crop)) %>% droplevels()
      if (nrow(te) > 0) folds[[s]] <- list(train = tr, test = te)
    }
    folds
  }

  folds_Y <- build_loso_folds(d_Y)
  folds_U <- build_loso_folds(d_U)
  total_loso_fits <- length(core_jobs) / 2L * (length(folds_Y) + length(folds_U))
  unlink(list.files(status_dir, pattern = "^loso_.*\\.done$", full.names = TRUE))
  t_phase_loso <- Sys.time()
  cat(render_pbar(0L, as.integer(total_loso_fits), t_phase_loso, "LOSO FOLDS "), "\n")
  flush.console()

  # Parallelize ACROSS the 14 model architectures (4 workers x 4 chains = 16 cores).
  # Each worker owns 1 unique architecture and loops over its 5 sites sequentially,
  # reusing that architecture's precompiled binary in models_clean/stan_bins/<name>/
  # with ZERO C++ recompilations and ZERO parallel file collisions!
  run_one_loso_model <- function(job) {
    t0 <- Sys.time()
    folds <- if (job$tag == "Y") folds_Y else folds_U
    resp_tag <- if (job$tag == "Y") "yield" else "uptake"
    this_stan_dir <- file.path(stan_bin_dir, job$name)
    if (!dir.exists(this_stan_dir)) dir.create(this_stan_dir, recursive = TRUE)
    if (brms_backend == "cmdstanr") {
      options(cmdstanr_write_stan_file_dir = this_stan_dir)
    }

    # Load Phase 1/2 compiled model so update(..., recompile = FALSE) skips C++ compilation
    base_rds <- file.path(mod_dir, paste0(job$name, ".rds"))
    base_mod <- if (file.exists(base_rds)) readRDS(base_rds) else NULL

    cat(sprintf("[%s] START LOSO %-18s (5 sites)\n", format(t0, "%H:%M:%S"), paste0(resp_tag, "_", job$key)))
    flush.console()

    preds_list <- list()
    for (s in names(folds)) {
      t_fold <- Sys.time()
      tr <- folds[[s]]$train
      te <- folds[[s]]$test
      fname <- file.path(loso_dir, paste0("loso_", resp_tag, "_", job$key, "_", s))
      rds_file <- paste0(fname, ".rds")

      if (file.exists(rds_file)) {
        mod <- readRDS(rds_file)
      } else {
        init_loso <- make_smart_inits(job$formula, tr, job$prior, job$resp, job$stp, job$nl, chains_n)

        fit_with_brm <- function() {
          args <- list(
            formula    = job$formula,
            data       = tr,
            prior      = job$prior,
            family     = gaussian(),
            backend    = brms_backend,
            chains     = chains_n,
            cores      = chains_n,
            iter       = loso_iter_n,
            warmup     = loso_warm_n,
            init       = init_loso,
            seed       = 2026,
            silent     = 0,
            refresh    = 250,
            control    = list(adapt_delta = 0.95, max_treedepth = 10),
            file       = fname,
            file_refit = "on_change"
          )
          if (brms_backend == "cmdstanr" && threads_n > 1L) args$threads <- threading(threads_n)
          do.call(brm, args)
        }

        mod <- if (!is.null(base_mod)) {
          tryCatch(
            update(
              base_mod,
              newdata    = tr,
              recompile  = FALSE,
              chains     = chains_n,
              cores      = chains_n,
              iter       = loso_iter_n,
              warmup     = loso_warm_n,
              init       = init_loso,
              seed       = 2026,
              silent     = 0,
              refresh    = 250,
              control    = list(adapt_delta = 0.95, max_treedepth = 10),
              file       = fname,
              file_refit = "on_change"
            ),
            error = function(e) {
              message(sprintf("update(recompile=FALSE) fallback for %s/%s: %s", job$name, s, e$message))
              fit_with_brm()
            }
          )
        } else {
          fit_with_brm()
        }
      }

      # Population-level (unseen site!) prediction & log-likelihood
      p_hat  <- fitted(mod, newdata = te, re_formula = NA)[, "Estimate"]
      ll_mat <- log_lik(mod, newdata = te, re_formula = NA)
      lpd_i  <- apply(ll_mat, 2, function(x) { m <- max(x); m + log(mean(exp(x - m))) })

      preds_list[[s]] <- data.frame(
        response = resp_tag,
        model    = job$key,
        site     = s,
        plot_nr  = te$plot_nr,
        year     = te$year,
        crop     = as.character(te$crop),
        obs      = te[[job$resp]],
        pred     = p_hat,
        lpd      = lpd_i,
        stringsAsFactors = FALSE
      )
      rm(mod); gc()

      fold_min <- as.numeric(difftime(Sys.time(), t_fold, units = "mins"))
      writeLines("done", file.path(status_dir, paste0("loso_", resp_tag, "_", job$key, "_", s, ".done")))
      n_done_loso <- length(list.files(status_dir, pattern = "^loso_.*\\.done$"))
      cat(sprintf("[%s] FOLD  %-18s [%s] (%.1f min)\n%s\n",
                  format(Sys.time(), "%H:%M:%S"), paste0(resp_tag, "_", job$key), s, fold_min,
                  render_pbar(n_done_loso, as.integer(total_loso_fits), t_phase_loso, "LOSO FOLDS ")))
      flush.console()
    }
    rm(base_mod); gc()

    elapsed_min <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
    cat(sprintf("[%s] DONE  LOSO %-18s (%.1f min)\n",
                format(Sys.time(), "%H:%M:%S"), paste0(resp_tag, "_", job$key), elapsed_min))
    flush.console()
    bind_rows(preds_list)
  }

  # Run all 14 model architectures (70 LOSO fits total) in LPT order across n_workers
  loso_all_df <- bind_rows(run_parallel_tasks(core_jobs, run_one_loso_model))

  summarise_loso <- function(df_sub) {
    summary_df <- df_sub %>%
      group_by(response, model) %>%
      summarise(
        n_obs     = n(),
        LOSO_RMSE = sqrt(mean((obs - pred)^2, na.rm = TRUE)),
        LOSO_MAE  = mean(abs(obs - pred), na.rm = TRUE),
        LOSO_R2   = 1 - sum((obs - pred)^2, na.rm = TRUE) / sum((obs - mean(obs, na.rm = TRUE))^2, na.rm = TRUE),
        LOSO_ELPD = sum(lpd, na.rm = TRUE),
        .groups   = "drop"
      ) %>%
      arrange(desc(LOSO_ELPD))
    list(predictions = df_sub, summary = summary_df)
  }

  loso_Y <- summarise_loso(loso_all_df %>% filter(response == "yield"))
  loso_U <- summarise_loso(loso_all_df %>% filter(response == "uptake"))

  saveRDS(list(yield = loso_Y, uptake = loso_U), file.path(data_dir, "loso_results.rds"))
  cat("\nSAVED data/loso_results.rds successfully!\n")
  print(loso_Y$summary)
  print(loso_U$summary)
}

cat("\nALL CLUSTER TASKS COMPLETE.\n")
