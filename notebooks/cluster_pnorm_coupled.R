# ==============================================================================
# Coupled Smooth-Liebig p-Norm Supply-Demand Suite (Native CmdStan)
# ==============================================================================
# Jointly models Yield (dt/ha DM) and Strict Whole-Plant P Uptake (kg P/ha)
# on complete joint plot-years (n = 3,137) via ONE shared soil P supply and
# ONE shared multiplicative pedoclimatic ceiling Y_pot(crop, site, year).
#
# Models compared symmetrically (all using P_CO2 & unconfounded fixed-I_ref buffers):
#   1. pnorm_null : P_CO2 only (K = 0 covariates)
#   2. pnorm_heur : P_CO2 + 7 agronomic covariates (pH, clay, Corg, Ca, N, T, Pr)
#   3. pnorm_mech : P_CO2 + fixed-I_ref b_ptf_ref + k_site + N + T + Pr
#   4. pnorm_iek  : P_CO2 + fixed-I_ref b_iek_ref + k_site + N + T + Pr (AAE10-free!)
#
# Includes:
#   - Full-dataset posterior + marginal Yield & Uptake PSIS-LOO + joint PSIS-LOO
#   - Crop physiological C_P,min, C_P,max, luxury ratio delta_lux, and global Liebig p
#   - Bumper-year vs low-yield-year P-limitation calibration check
#   - 5-fold leak-free LOSO-CV predicting UNSEEN sites with ZERO observed U or Y!
#
# Run on OnDemand (16 cores / 64 GB RAM):
#   nohup env N_CORES=16 Rscript notebooks/cluster_pnorm_coupled.R > pnorm_run.log 2>&1 &
# ==============================================================================

Sys.setenv(
  OMP_NUM_THREADS        = "1",
  OPENBLAS_NUM_THREADS   = "1",
  MKL_NUM_THREADS        = "1",
  VECLIB_MAXIMUM_THREADS = "1"
)

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(cmdstanr)
  library(posterior)
  library(loo)
  library(lme4)
  library(parallel)
})

root_dir   <- if (file.exists("data/D_agro_clean.rds")) "." else ".."
data_dir   <- file.path(root_dir, "data")
mod_dir    <- file.path(root_dir, "models_pnorm")
status_dir <- file.path(mod_dir, ".status")
if (!dir.exists(mod_dir))    dir.create(mod_dir, recursive = TRUE)
if (!dir.exists(status_dir)) dir.create(status_dir, recursive = TRUE)

stan_file <- file.path(root_dir, "notebooks", "pnorm_coupled.stan")
stopifnot(file.exists(stan_file))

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
n_workers   <- max(1L, min(4L, floor(avail_cores / chains_n)))
if (.Platform$OS.type == "windows") n_workers <- 1L
iter_warm   <- 1000L
iter_samp   <- 1000L
loso_warm   <- 750L
loso_samp   <- 750L

cat(sprintf("Coupled p-Norm Compute Config: %d cores -> %d parallel workers x %d chains\n",
            avail_cores, n_workers, chains_n))
flush.console()

# ------------------------------------------------------------------------------
# 1. LOAD JOINT COMPLETE-CASE DATASET (BOTH Yield & Strict Uptake non-NA)
# ------------------------------------------------------------------------------
d_agro <- readRDS(file.path(data_dir, "D_agro_clean.rds"))
d_soil <- readRDS(file.path(data_dir, "D_soil_QI_clean.rds"))

d_joint <- d_agro %>%
  filter(!is.na(annual_yield_mp_DM), !is.na(annual_P_uptake),
         annual_yield_mp_DM > 0, annual_P_uptake > 0) %>%
  droplevels()

cat(sprintf("Loaded complete joint Yield+Uptake dataset: n = %d (%d crops, %d sites)\n",
            nrow(d_joint), nlevels(d_joint$crop), nlevels(d_joint$site)))

# Official GRUD domain-anchored prior centers (zero data peeking into observed Y or U!)
crop_levels <- levels(d_joint$crop)
grud_priors <- d_joint %>%
  group_by(crop) %>%
  summarise(
    Y_ref_med  = median(Y_ref_DM, na.rm = TRUE),
    U_norm_med = median(P_up_norm, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(match(crop, crop_levels))

ln_A_prior_mu    <- log(grud_priors$Y_ref_med)
# Cmin prior centered at 75% of GRUD norm P concentration (kg P per dt main-product DM)
ln_Cmin_prior_mu <- log(0.75 * grud_priors$U_norm_med / grud_priors$Y_ref_med)

cat("GRUD-anchored prior centers (Y_ref dt/ha | Cmin_prior g P/kg DM):\n")
print(data.frame(
  crop = crop_levels,
  Y_ref_dt = round(exp(ln_A_prior_mu), 1),
  Cmin_prior_gkg = round(10 * exp(ln_Cmin_prior_mu), 2)
))

# ------------------------------------------------------------------------------
# 2. COMPILE SINGLE SHARED STAN BINARY ONCE (ZERO RACE CONDITIONS!)
# ------------------------------------------------------------------------------
cat("\nCompiling notebooks/pnorm_coupled.stan once...\n")
flush.console()
mod_exe <- cmdstan_model(stan_file, dir = mod_dir)
cat("Compiled successfully:", mod_exe$exe_file(), "\n")
flush.console()

# Helper: build Stan data & smart initial values
build_stan_data <- function(df, cov_cols) {
  sy_f <- factor(paste0(df$site, "_", df$year))
  X_mat <- if (length(cov_cols) > 0) {
    as.matrix(df[, cov_cols, drop = FALSE])
  } else {
    matrix(0, nrow = nrow(df), ncol = 0)
  }
  list(
    N    = nrow(df),
    C    = length(crop_levels),
    S    = nlevels(factor(df$site)),
    SY   = nlevels(sy_f),
    K    = ncol(X_mat),
    crop = as.integer(factor(df$crop, levels = crop_levels)),
    site = as.integer(factor(df$site)),
    sy   = as.integer(sy_f),
    ln_STP = log(df$soil_0_20_P_CO2),
    X    = X_mat,
    Y    = df$annual_yield_mp_DM,
    U    = df$annual_P_uptake,
    ln_A_prior_mu    = ln_A_prior_mu,
    ln_Cmin_prior_mu = ln_Cmin_prior_mu
  )
}

make_pnorm_inits <- function(sdata, n_chains = chains_n) {
  lapply(seq_len(n_chains), function(cid) {
    set.seed(2026L + cid)
    list(
      ln_A    = sdata$ln_A_prior_mu + rnorm(sdata$C, 0, 0.05),
      sd_site = 0.12 * exp(rnorm(1, 0, 0.1)),
      z_site  = rnorm(sdata$S, 0, 0.05),
      sd_sy   = 0.18 * exp(rnorm(1, 0, 0.1)),
      z_sy    = rnorm(sdata$SY, 0, 0.05),
      ln_s0   = rep(3.2, sdata$C) + rnorm(sdata$C, 0, 0.1),
      ln_s1   = rep(3.6, sdata$C) + rnorm(sdata$C, 0, 0.1),
      beta    = if (sdata$K > 0) rnorm(sdata$K, 0, 0.05) else numeric(0),
      ln_Cmin = sdata$ln_Cmin_prior_mu + rnorm(sdata$C, 0, 0.05),
      ln_dlux = rep(-1.0, sdata$C) + rnorm(sdata$C, 0, 0.1),
      ln_p    = 0.7 + rnorm(1, 0, 0.1),
      sigma_Y = pmax(2.0, 0.12 * exp(sdata$ln_A_prior_mu)),
      sigma_U = rep(4.0, sdata$C),
      rho     = rep(0.65, sdata$C)
    )
  })
}

# Log-sum-exp in R for exact posterior predictions on held-out sites
lse2 <- function(a, b) {
  m <- pmax(a, b)
  m + log(exp(a - m) + exp(b - m))
}

# Population-level (re_formula = NA) prediction on new/held-out data (ZERO observed U or Y used!)
predict_pnorm_marginal <- function(draws_df, df_new, cov_cols, max_draws = 500L) {
  nd <- nrow(draws_df)
  idx <- if (nd > max_draws) round(seq(1, nd, length.out = max_draws)) else seq_len(nd)
  dr <- draws_df[idx, , drop = FALSE]
  D  <- nrow(dr)
  N  <- nrow(df_new)
  c_idx <- as.integer(factor(df_new$crop, levels = crop_levels))
  ln_stp <- log(df_new$soil_0_20_P_CO2)
  X_mat <- if (length(cov_cols) > 0) as.matrix(df_new[, cov_cols, drop = FALSE]) else NULL

  lnA_m    <- as.matrix(dr[, paste0("ln_A[", seq_along(crop_levels), "]"), drop = FALSE])
  lns0_m   <- as.matrix(dr[, paste0("ln_s0[", seq_along(crop_levels), "]"), drop = FALSE])
  lns1_m   <- as.matrix(dr[, paste0("ln_s1[", seq_along(crop_levels), "]"), drop = FALSE])
  lnCmin_m <- as.matrix(dr[, paste0("ln_Cmin[", seq_along(crop_levels), "]"), drop = FALSE])
  lnCmax_m <- as.matrix(dr[, paste0("ln_Cmax[", seq_along(crop_levels), "]"), drop = FALSE])
  sY_m     <- as.matrix(dr[, paste0("sigma_Y[", seq_along(crop_levels), "]"), drop = FALSE])
  sU_m     <- as.matrix(dr[, paste0("sigma_U[", seq_along(crop_levels), "]"), drop = FALSE])
  p_vec    <- dr$p_norm
  beta_m   <- if (length(cov_cols) > 0) {
    as.matrix(dr[, paste0("beta[", seq_along(cov_cols), "]"), drop = FALSE])
  } else NULL

  pred_Y <- matrix(NA_real_, nrow = D, ncol = N)
  pred_U <- matrix(NA_real_, nrow = D, ncol = N)
  ll_Y   <- matrix(NA_real_, nrow = D, ncol = N)
  ll_U   <- matrix(NA_real_, nrow = D, ncol = N)

  for (d in seq_len(D)) {
    p <- p_vec[d]
    inv_p <- 1 / p
    eta <- if (!is.null(X_mat)) as.numeric(X_mat %*% beta_m[d, ]) else rep(0, N)
    ln_Ypot <- lnA_m[d, c_idx]
    ln_Psup <- lse2(lns0_m[d, c_idx], lns1_m[d, c_idx] + ln_stp) + eta
    ln_YP   <- ln_Psup - lnCmin_m[d, c_idx]
    ln_Umax <- ln_Ypot + lnCmax_m[d, c_idx]

    mY <- exp(-inv_p * lse2(-p * ln_Ypot, -p * ln_YP))
    mU <- exp(-inv_p * lse2(-p * ln_Umax, -p * ln_Psup))
    pred_Y[d, ] <- mY
    pred_U[d, ] <- mU
    ll_Y[d, ]   <- dnorm(df_new$annual_yield_mp_DM, mean = mY, sd = sY_m[d, c_idx], log = TRUE)
    ll_U[d, ]   <- dnorm(df_new$annual_P_uptake,    mean = mU, sd = sU_m[d, c_idx], log = TRUE)
  }

  lpd_fn <- function(ll) apply(ll, 2, function(x) { m <- max(x); m + log(mean(exp(x - m))) })
  list(
    Y_hat = colMeans(pred_Y),
    U_hat = colMeans(pred_U),
    lpd_Y = lpd_fn(ll_Y),
    lpd_U = lpd_fn(ll_U)
  )
}

# ------------------------------------------------------------------------------
# 3. FIT ALL 4 CORE COUPLED p-NORM MODELS IN PARALLEL (4 workers x 4 chains = 16 cores!)
# ------------------------------------------------------------------------------
pnorm_specs <- list(
  pnorm_null = character(0),
  pnorm_heur = c("z_pH", "z_ln_clay", "z_ln_Corg", "z_ln_Ca", "z_fert_N", "z_juv_temp", "z_juv_prec"),
  pnorm_mech = c("z_ln_inv_b_ref", "z_ln_k_site", "z_fert_N", "z_juv_temp", "z_juv_prec"),
  pnorm_iek  = c("z_ln_inv_b_iek_ref", "z_ln_k_site", "z_fert_N", "z_juv_temp", "z_juv_prec")
)

fit_one_pnorm <- function(m_name) {
  t0 <- Sys.time()
  cov_cols <- pnorm_specs[[m_name]]
  cat(sprintf("[%s] START %s (n=%d, K=%d)\n", format(t0, "%H:%M:%S"), m_name, nrow(d_joint), length(cov_cols)))
  flush.console()

  sdata <- build_stan_data(d_joint, cov_cols)
  fit <- mod_exe$sample(
    data            = sdata,
    chains          = chains_n,
    parallel_chains = chains_n,
    iter_warmup     = iter_warm,
    iter_sampling   = iter_samp,
    init            = make_pnorm_inits(sdata, chains_n),
    adapt_delta     = 0.95,
    max_treedepth   = 10,
    seed            = 2026,
    refresh         = 250,
    show_messages   = TRUE
  )
  fit$save_object(file.path(mod_dir, paste0(m_name, ".rds")))

  # Diagnostics on core parameters
  core_vars <- c("p_norm", "sd_site", "sd_sy", "A_pot_dt_ha", "Cmin_g_per_kgDM",
                 "Cmax_g_per_kgDM", "delta_lux", "sigma_Y", "sigma_U", "rho")
  if (length(cov_cols) > 0) core_vars <- c(core_vars, "beta")
  sum_df <- as.data.frame(fit$summary(variables = core_vars))
  s_diag <- fit$diagnostic_summary(quiet = TRUE)

  # Separate marginal Yield LOO, marginal Uptake LOO, and joint bivariate LOO
  loo_Y     <- fit$loo(variables = "log_lik_Y",     cores = chains_n)
  loo_U     <- fit$loo(variables = "log_lik_U",     cores = chains_n)
  loo_joint <- fit$loo(variables = "log_lik_joint", cores = chains_n)

  # Conditional & marginal RMSE / R2
  muY_cond <- fit$summary("mu_Y", "mean")$mean
  muU_cond <- fit$summary("mu_U", "mean")$mean
  draws_df <- as_draws_df(fit$draws(variables = c("ln_A", "ln_s0", "ln_s1", "ln_Cmin", "ln_Cmax",
                                                  "p_norm", "sigma_Y", "sigma_U",
                                                  if (length(cov_cols) > 0) "beta" else NULL)))
  mp <- predict_pnorm_marginal(draws_df, d_joint, cov_cols, max_draws = 400L)

  r2_fn <- function(y, p) 1 - sum((y - p)^2) / sum((y - mean(y))^2)
  rmse_fn <- function(y, p) sqrt(mean((y - p)^2))

  perf <- data.frame(
    model         = m_name,
    max_Rhat      = round(max(sum_df$rhat, na.rm = TRUE), 4),
    min_Bulk_ESS  = round(min(sum_df$ess_bulk, na.rm = TRUE), 0),
    n_divergent   = sum(s_diag$num_divergent),
    n_max_td      = sum(s_diag$num_max_treedepth),
    Y_R2_cond     = round(r2_fn(d_joint$annual_yield_mp_DM, muY_cond), 4),
    Y_R2_marg     = round(r2_fn(d_joint$annual_yield_mp_DM, mp$Y_hat), 4),
    Y_RMSE_cond   = round(rmse_fn(d_joint$annual_yield_mp_DM, muY_cond), 2),
    Y_RMSE_marg   = round(rmse_fn(d_joint$annual_yield_mp_DM, mp$Y_hat), 2),
    U_R2_cond     = round(r2_fn(d_joint$annual_P_uptake, muU_cond), 4),
    U_R2_marg     = round(r2_fn(d_joint$annual_P_uptake, mp$U_hat), 4),
    U_RMSE_cond   = round(rmse_fn(d_joint$annual_P_uptake, muU_cond), 2),
    U_RMSE_marg   = round(rmse_fn(d_joint$annual_P_uptake, mp$U_hat), 2),
    elpd_Y        = round(loo_Y$estimates["elpd_loo", "Estimate"], 1),
    elpd_U        = round(loo_U$estimates["elpd_loo", "Estimate"], 1),
    elpd_joint    = round(loo_joint$estimates["elpd_loo", "Estimate"], 1),
    p_norm_med    = round(median(draws_df$p_norm), 3),
    stringsAsFactors = FALSE
  )

  # Crop physiological summary table
  phys_tbl <- data.frame(
    model = m_name,
    crop  = crop_levels,
    A_pot = round(sum_df$median[match(paste0("A_pot_dt_ha[", seq_along(crop_levels), "]"), sum_df$variable)], 1),
    Cmin_gkg = round(sum_df$median[match(paste0("Cmin_g_per_kgDM[", seq_along(crop_levels), "]"), sum_df$variable)], 2),
    Cmax_gkg = round(sum_df$median[match(paste0("Cmax_g_per_kgDM[", seq_along(crop_levels), "]"), sum_df$variable)], 2),
    delta_lux = round(sum_df$median[match(paste0("delta_lux[", seq_along(crop_levels), "]"), sum_df$variable)], 2),
    rho_YU = round(sum_df$median[match(paste0("rho[", seq_along(crop_levels), "]"), sum_df$variable)], 3),
    stringsAsFactors = FALSE
  )

  # Covariate beta table
  beta_tbl <- NULL
  if (length(cov_cols) > 0) {
    beta_tbl <- sum_df %>%
      filter(grepl("^beta\\[", variable)) %>%
      mutate(model = m_name, covariate = cov_cols) %>%
      select(model, covariate, mean, median, sd, q5, q95, rhat, ess_bulk)
  }

  elapsed <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  cat(sprintf("[%s] DONE  %s (%.1f min | max_Rhat=%.4f | div=%d | p_norm=%.2f | elpd_Y=%.1f | elpd_U=%.1f)\n",
              format(Sys.time(), "%H:%M:%S"), m_name, elapsed,
              perf$max_Rhat, perf$n_divergent, perf$p_norm_med, perf$elpd_Y, perf$elpd_U))
  flush.console()

  list(
    perf = perf, phys = phys_tbl, betas = beta_tbl, summary = sum_df,
    loo_Y = loo_Y, loo_U = loo_U, loo_joint = loo_joint,
    cond_Y = muY_cond, cond_U = muU_cond
  )
}

cat(sprintf("\n==================== PHASE 1: 4 COUPLED p-NORM MODELS (%d parallel workers) ====================\n", n_workers))
flush.console()
core_names <- names(pnorm_specs)
core_out <- if (n_workers > 1L) {
  parallel::mclapply(core_names, fit_one_pnorm, mc.cores = n_workers, mc.preschedule = FALSE)
} else {
  lapply(core_names, fit_one_pnorm)
}
for (i in seq_along(core_out)) {
  if (is.null(core_out[[i]]) || inherits(core_out[[i]], "try-error")) {
    stop(sprintf("pnorm worker failed on %s: %s", core_names[i], as.character(core_out[[i]])))
  }
}
names(core_out) <- core_names

# Robust named LOO comparisons
cmp_named <- function(res_list, slot) {
  nms <- names(res_list)
  loos <- setNames(lapply(nms, function(nm) {
    l <- res_list[[nm]][[slot]]; attr(l, "model_name") <- nm; l
  }), nms)
  cmp <- loo::loo_compare(x = loos)
  df <- as.data.frame(cmp)
  rn <- rownames(cmp)
  if (is.null(rn) || !all(rn %in% nms)) {
    ev <- sapply(loos, function(l) l$estimates["elpd_loo", "Estimate"])
    rn <- sapply(df$elpd_loo, function(v) nms[which.min(abs(ev - v))])
  }
  df$model <- as.character(rn); rownames(df) <- df$model; df
}

perf_table  <- bind_rows(lapply(core_out, `[[`, "perf"))
phys_table  <- bind_rows(lapply(core_out, `[[`, "phys"))
beta_table  <- bind_rows(lapply(core_out, `[[`, "betas"))
comp_Y_p    <- cmp_named(core_out, "loo_Y")
comp_U_p    <- cmp_named(core_out, "loo_U")
comp_J_p    <- cmp_named(core_out, "loo_joint")

# Save Phase 1 payload immediately before LOSO-CV
pnorm_payload <- list(
  meta       = list(generated_at = Sys.time(), n_joint = nrow(d_joint), crops = crop_levels, sites = levels(d_joint$site)),
  perf       = perf_table,
  comp_Y     = comp_Y_p,
  comp_U     = comp_U_p,
  comp_joint = comp_J_p,
  physiology = phys_table,
  betas      = beta_table,
  summaries  = lapply(core_out, `[[`, "summary"),
  loso       = NULL
)
saveRDS(pnorm_payload, file.path(data_dir, "pnorm_results.rds"))
cat("\nSAVED Phase 1 data/pnorm_results.rds!\n")
print(perf_table)
print(beta_table)

# ------------------------------------------------------------------------------
# 4. PHASE 2: LEAK-FREE 5-FOLD LOSO-CV (PREDICTS Y & U ON UNSEEN SITE WITH ZERO U!)
# ------------------------------------------------------------------------------
RUN_LOSO <- tolower(Sys.getenv("RUN_LOSO", "true")) != "false"
if (RUN_LOSO) {
  cat("\n==================== PHASE 2: COUPLED p-NORM 5-FOLD LOSO-CV ====================\n")
  flush.console()

  add_leakfree_ref <- function(train_df, test_df, held_site) {
    soil_tr <- d_soil %>% filter(site != held_site)
    mu_c <- mean(log(soil_tr$clay_clean)); sd_c <- sd(log(soil_tr$clay_clean))
    mu_p <- mean(soil_tr$pH_clean);        sd_p <- sd(soil_tr$pH_clean)
    mu_o <- mean(log(soil_tr$Corg_clean)); sd_o <- sd(log(soil_tr$Corg_clean))
    mu_a <- mean(log(soil_tr$Ca_clean));   sd_a <- sd(log(soil_tr$Ca_clean))
    std_s <- function(df) {
      df %>% mutate(
        z_c_f = (log(clay_clean) - mu_c) / sd_c,
        z_p_f = (pH_clean - mu_p) / sd_p,
        z_o_f = (log(Corg_clean) - mu_o) / sd_o,
        z_a_f = (log(Ca_clean) - mu_a) / sd_a
      )
    }
    m_qi <- lmer(ln_Q ~ ln_I * (z_c_f + z_p_f + z_o_f + z_a_f) + (1 | site:plot_nr), data = std_s(soil_tr))
    cf <- fixef(m_qi)
    gcf <- function(nm) if (nm %in% names(cf)) unname(cf[nm]) else 0
    gint <- function(v1, v2) {
      n1 <- paste0(v1, ":", v2); n2 <- paste0(v2, ":", v1)
      if (n1 %in% names(cf)) return(unname(cf[n1]))
      if (n2 %in% names(cf)) return(unname(cf[n2]))
      0
    }
    pred_ref <- function(df) {
      df2 <- std_s(df)
      inv_n <- pmax(0.05, gcf("ln_I") + gint("ln_I", "z_c_f") * df2$z_c_f + gint("ln_I", "z_p_f") * df2$z_p_f +
                          gint("ln_I", "z_o_f") * df2$z_o_f + gint("ln_I", "z_a_f") * df2$z_a_f)
      ln_Kf <- gcf("(Intercept)") + gcf("z_c_f") * df2$z_c_f + gcf("z_p_f") * df2$z_p_f +
               gcf("z_o_f") * df2$z_o_f + gcf("z_a_f") * df2$z_a_f
      log(1 / (exp(ln_Kf) * inv_n * (0.5^(inv_n - 1))))
    }
    tr_b <- pred_ref(train_df); te_b <- pred_ref(test_df)
    train_df$z_ln_inv_b_ref <- (tr_b - mean(tr_b)) / sd(tr_b)
    test_df$z_ln_inv_b_ref  <- (te_b - mean(tr_b)) / sd(tr_b)

    tr_i <- log(train_df$inv_b_iek_ref); te_i <- log(test_df$inv_b_iek_ref)
    train_df$z_ln_inv_b_iek_ref <- (tr_i - mean(tr_i)) / sd(tr_i)
    test_df$z_ln_inv_b_iek_ref  <- (te_i - mean(tr_i)) / sd(tr_i)
    list(train = train_df, test = test_df)
  }

  folds <- list()
  for (s in levels(d_joint$site)) {
    lf <- add_leakfree_ref(d_joint %>% filter(site != s) %>% droplevels(),
                           d_joint %>% filter(site == s) %>% droplevels(), s)
    folds[[s]] <- lf
  }

  run_pnorm_loso_model <- function(m_name) {
    cov_cols <- pnorm_specs[[m_name]]
    out_list <- list()
    for (s in names(folds)) {
      t0 <- Sys.time()
      tr <- folds[[s]]$train; te <- folds[[s]]$test
      sdata <- build_stan_data(tr, cov_cols)
      fit <- mod_exe$sample(
        data = sdata, chains = chains_n, parallel_chains = chains_n,
        iter_warmup = loso_warm, iter_sampling = loso_samp,
        init = make_pnorm_inits(sdata, chains_n),
        adapt_delta = 0.95, max_treedepth = 10, seed = 2026, refresh = 250, show_messages = FALSE
      )
      draws_df <- as_draws_df(fit$draws(variables = c("ln_A", "ln_s0", "ln_s1", "ln_Cmin", "ln_Cmax",
                                                      "p_norm", "sigma_Y", "sigma_U",
                                                      if (length(cov_cols) > 0) "beta" else NULL)))
      mp <- predict_pnorm_marginal(draws_df, te, cov_cols, max_draws = 400L)
      out_list[[s]] <- data.frame(
        model = m_name, site = s, plot_nr = te$plot_nr, year = te$year, crop = as.character(te$crop),
        obs_Y = te$annual_yield_mp_DM, pred_Y = mp$Y_hat, lpd_Y = mp$lpd_Y,
        obs_U = te$annual_P_uptake,    pred_U = mp$U_hat, lpd_U = mp$lpd_U,
        stringsAsFactors = FALSE
      )
      cat(sprintf("[%s] LOSO %s [%s] done (%.1f min)\n",
                  format(Sys.time(), "%H:%M:%S"), m_name, s, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
      flush.console()
    }
    bind_rows(out_list)
  }

  loso_out <- if (n_workers > 1L) {
    parallel::mclapply(core_names, run_pnorm_loso_model, mc.cores = n_workers, mc.preschedule = FALSE)
  } else {
    lapply(core_names, run_pnorm_loso_model)
  }
  for (i in seq_along(loso_out)) {
    if (is.null(loso_out[[i]]) || inherits(loso_out[[i]], "try-error")) {
      stop(sprintf("pnorm LOSO worker failed on %s: %s", core_names[i], as.character(loso_out[[i]])))
    }
  }
  loso_preds <- bind_rows(loso_out)
  loso_summary <- loso_preds %>%
    group_by(model) %>%
    summarise(
      n_obs       = n(),
      Y_LOSO_RMSE = round(sqrt(mean((obs_Y - pred_Y)^2)), 2),
      Y_LOSO_R2   = round(1 - sum((obs_Y - pred_Y)^2) / sum((obs_Y - mean(obs_Y))^2), 4),
      Y_LOSO_ELPD = round(sum(lpd_Y), 1),
      U_LOSO_RMSE = round(sqrt(mean((obs_U - pred_U)^2)), 2),
      U_LOSO_R2   = round(1 - sum((obs_U - pred_U)^2) / sum((obs_U - mean(obs_U))^2), 4),
      U_LOSO_ELPD = round(sum(lpd_U), 1),
      .groups = "drop"
    ) %>%
    arrange(desc(Y_LOSO_ELPD))

  pnorm_payload$loso <- list(predictions = loso_preds, summary = loso_summary)
  saveRDS(pnorm_payload, file.path(data_dir, "pnorm_results.rds"))
  cat("\n=== COUPLED p-NORM LOSO-CV SUMMARY ===\n")
  print(as.data.frame(loso_summary))
}

cat("\nALL COUPLED p-NORM TASKS COMPLETE.\n")
