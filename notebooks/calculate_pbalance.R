# ==============================================================================
# Honest 30-Year Cumulative P-Removal & P-Balance Evaluation
# ==============================================================================
# Evaluates apples-to-apples across ALL 120 plots (5 Option-A TSP sites):
#   1. Cumulative observed vs predicted P removal (uptake, kg P/ha) on complete
#      main-crop plot-years:
#        - Deterministic GRUD Static Norm (P_up_norm)
#        - Bayesian GRUD Base CO2 / AAE10
#        - Bayesian Null CO2, Heuristic CO2, Heuristic AAE10, Mechanistic CO2
#      Reported BOTH conditional (known site/year) AND marginal (re_formula = NA),
#      plus true out-of-site LOSO-CV cumulative P removal if data/loso_results.rds exists!
#   2. Resulting cumulative P-balance error (holding actual fert_P_tot constant)
#   3. 30-year soil P legacy sensitivity on the 59 measured kinetic plots:
#      How well P_CO2, P_AAE10, Pv_labile, and P_desorb (PS) explain Cum_P_bal.
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(brms)
})

root_dir <- if (file.exists("data/D_agro_clean.rds")) "." else ".."
data_dir <- file.path(root_dir, "data")
mod_dir  <- if (dir.exists(file.path(root_dir, "models_hill"))) {
  file.path(root_dir, "models_hill")
} else {
  file.path(root_dir, "models_clean")
}

d_agro <- readRDS(file.path(data_dir, "D_agro_clean.rds"))
d_kin  <- readRDS(file.path(data_dir, "D_kin59_clean.rds"))

# Restrict strictly to rows with valid strict whole-plant uptake AND valid fertilizer applied
d_eval <- d_agro %>%
  filter(!is.na(annual_P_uptake), !is.na(fert_P_tot), !is.na(P_up_norm)) %>%
  droplevels()

cat(sprintf("Evaluating cumulative P-removal & P-balance across %d plot-years (%d unique plots, %d sites)\n",
            nrow(d_eval), n_distinct(paste(d_eval$site, d_eval$plot_nr)), nlevels(d_eval$site)))

# Helper to compute RMSE, MAE, Bias, R2 cleanly
calc_metrics <- function(obs, pred) {
  ok <- !is.na(obs) & !is.na(pred)
  o <- obs[ok]; p <- pred[ok]
  data.frame(
    n    = length(o),
    RMSE = sqrt(mean((o - p)^2)),
    MAE  = mean(abs(o - p)),
    Bias = mean(p - o),
    R2   = 1 - sum((o - p)^2) / sum((o - mean(o))^2)
  )
}

# Load all 7 converged Bayesian Uptake models and generate conditional + marginal predictions
model_files <- c(
  base_co2 = "clean_base_uptake_co2.rds",
  base_aae = "clean_base_uptake_aae.rds",
  null_co2 = "clean_null_uptake_co2.rds",
  heur_co2 = "clean_heur_uptake_co2.rds",
  heur_aae = "clean_heur_uptake_aae.rds",
  mech_co2 = "clean_mech_uptake_co2.rds",
  mech_iek = "clean_mech_uptake_iek.rds"
)

preds_cond <- list(grud_norm = d_eval$P_up_norm)
preds_marg <- list(grud_norm = d_eval$P_up_norm)

for (nm in names(model_files)) {
  fp <- file.path(mod_dir, model_files[[nm]])
  if (!file.exists(fp)) {
    warning("Missing model file: ", fp)
    next
  }
  mod <- readRDS(fp)
  preds_cond[[nm]] <- fitted(mod, newdata = d_eval, re_formula = NULL)[, "Estimate"]
  preds_marg[[nm]] <- fitted(mod, newdata = d_eval, re_formula = NA)[, "Estimate"]
  rm(mod); gc()
}

# Attach predictions to d_eval
for (nm in names(preds_cond)) {
  d_eval[[paste0("U_cond_", nm)]] <- preds_cond[[nm]]
  d_eval[[paste0("U_marg_", nm)]] <- preds_marg[[nm]]
}

# Aggregate cumulatively per plot across all valid years (typically ~20-30 years per plot)
pbal_plot <- d_eval %>%
  group_by(site, plot_nr, treatment_ID) %>%
  summarise(
    n_years      = n(),
    Cum_fert_P   = sum(fert_P_tot),
    Cum_U_obs    = sum(annual_P_uptake),
    Cum_Pbal_obs = sum(fert_P_tot - annual_P_uptake),
    across(starts_with("U_cond_"), sum, .names = "Cum_{.col}"),
    across(starts_with("U_marg_"), sum, .names = "Cum_{.col}"),
    .groups = "drop"
  )

# Compute summary tables (1: Cumulative P-Removal/Uptake; 2: Resulting Cumulative P-Balance Closure)
eval_rows <- list()
for (nm in names(preds_cond)) {
  u_c <- pbal_plot[[paste0("Cum_U_cond_", nm)]]
  u_m <- pbal_plot[[paste0("Cum_U_marg_", nm)]]

  # P-removal metrics (honest: does NOT get inflated by known fert_P_tot!)
  m_uc <- calc_metrics(pbal_plot$Cum_U_obs, u_c) %>% mutate(Model = nm, Target = "Cum_P_Uptake", Scope = "Conditional (site/year)")
  m_um <- calc_metrics(pbal_plot$Cum_U_obs, u_m) %>% mutate(Model = nm, Target = "Cum_P_Uptake", Scope = "Marginal (re_formula=NA)")

  # Resulting cumulative P-balance closure (actual fert_P_tot - predicted cumulative uptake)
  m_bc <- calc_metrics(pbal_plot$Cum_Pbal_obs, pbal_plot$Cum_fert_P - u_c) %>% mutate(Model = nm, Target = "Cum_P_Balance", Scope = "Conditional (site/year)")
  m_bm <- calc_metrics(pbal_plot$Cum_Pbal_obs, pbal_plot$Cum_fert_P - u_m) %>% mutate(Model = nm, Target = "Cum_P_Balance", Scope = "Marginal (re_formula=NA)")

  eval_rows[[length(eval_rows) + 1]] <- bind_rows(m_uc, m_um, m_bc, m_bm)
}
summary_table <- bind_rows(eval_rows) %>%
  select(Target, Scope, Model, n, RMSE, MAE, Bias, R2)

# If LOSO-CV predictions exist, compute TRUE out-of-site cumulative P-removal & P-balance accuracy!
loso_pbal_summary <- NULL
loso_fp <- file.path(data_dir, "loso_results.rds")
if (file.exists(loso_fp)) {
  loso_res <- readRDS(loso_fp)
  loso_u <- loso_res$uptake$predictions %>%
    left_join(d_eval %>% select(site, plot_nr, year, fert_P_tot, P_up_norm) %>%
              mutate(site = as.character(site)),
              by = c("site", "plot_nr", "year")) %>%
    filter(!is.na(fert_P_tot))

  loso_agg <- loso_u %>%
    group_by(model, site, plot_nr) %>%
    summarise(
      n_years      = n(),
      Cum_fert_P   = sum(fert_P_tot),
      Cum_U_obs    = sum(obs),
      Cum_U_pred   = sum(pred),
      Cum_U_grud   = sum(P_up_norm),
      Cum_Pbal_obs = sum(fert_P_tot - obs),
      Cum_Pbal_pred = sum(fert_P_tot - pred),
      .groups = "drop"
    )

  loso_pbal_summary <- bind_rows(
    loso_agg %>%
      group_by(model) %>%
      summarise(
        Target = "Cum_P_Uptake",
        Scope  = "LOSO-CV (Unseen Site)",
        n      = n(),
        RMSE   = sqrt(mean((Cum_U_obs - Cum_U_pred)^2)),
        MAE    = mean(abs(Cum_U_obs - Cum_U_pred)),
        Bias   = mean(Cum_U_pred - Cum_U_obs),
        R2     = 1 - sum((Cum_U_obs - Cum_U_pred)^2) / sum((Cum_U_obs - mean(Cum_U_obs))^2),
        .groups = "drop"
      ) %>% rename(Model = model),
    loso_agg %>%
      group_by(model) %>%
      summarise(
        Target = "Cum_P_Balance",
        Scope  = "LOSO-CV (Unseen Site)",
        n      = n(),
        RMSE   = sqrt(mean((Cum_Pbal_obs - Cum_Pbal_pred)^2)),
        MAE    = mean(abs(Cum_Pbal_obs - Cum_Pbal_pred)),
        Bias   = mean(Cum_Pbal_pred - Cum_Pbal_obs),
        R2     = 1 - sum((Cum_Pbal_obs - Cum_Pbal_pred)^2) / sum((Cum_Pbal_obs - mean(Cum_Pbal_obs))^2),
        .groups = "drop"
      ) %>% rename(Model = model),
    # Add GRUD static norm on the exact same LOSO plots
    loso_agg %>% filter(model == first(model)) %>%
      summarise(
        Model  = "grud_norm",
        Target = "Cum_P_Uptake",
        Scope  = "LOSO-CV (Unseen Site)",
        n      = n(),
        RMSE   = sqrt(mean((Cum_U_obs - Cum_U_grud)^2)),
        MAE    = mean(abs(Cum_U_obs - Cum_U_grud)),
        Bias   = mean(Cum_U_grud - Cum_U_obs),
        R2     = 1 - sum((Cum_U_obs - Cum_U_grud)^2) / sum((Cum_U_obs - mean(Cum_U_obs))^2)
      )
  )
}

# 3. Direct 59-plot soil indicator sensitivity to 30-year Cumulative P Balance
legacy_models <- list(
  P_CO2     = lm(Cum_P_bal ~ log(P_CO2_latest), data = d_kin),
  P_AAE10   = lm(Cum_P_bal ~ log(P_AAE_latest), data = d_kin),
  Pv_labile = lm(Cum_P_bal ~ log(Pv_labile_mgL), data = d_kin),
  P_desorb  = lm(Cum_P_bal ~ log(PS), data = d_kin),
  v0_kPS    = lm(Cum_P_bal ~ log(v0_kPS), data = d_kin),
  P_CO2_site    = lm(Cum_P_bal ~ log(P_CO2_latest) + site, data = d_kin),
  P_AAE10_site  = lm(Cum_P_bal ~ log(P_AAE_latest) + site, data = d_kin),
  P_desorb_site = lm(Cum_P_bal ~ log(PS) + site, data = d_kin)
)
legacy_summary <- bind_rows(lapply(names(legacy_models), function(nm) {
  m <- legacy_models[[nm]]
  s <- summary(m)
  data.frame(
    Indicator = nm,
    R2 = round(s$r.squared, 3),
    Adj_R2 = round(s$adj.r.squared, 3),
    RMSE_kgP_ha = round(sqrt(mean(resid(m)^2)), 1),
    AIC = round(AIC(m), 1),
    stringsAsFactors = FALSE
  )
}))

res_pbal <- list(
  summary        = summary_table,
  loso_summary   = loso_pbal_summary,
  legacy_59plots = legacy_summary,
  plot_data      = pbal_plot
)

saveRDS(res_pbal, file.path(data_dir, "pbalance_results.rds"))
cat("\n=== CUMULATIVE P-REMOVAL & P-BALANCE SUMMARY ===\n")
print(as.data.frame(summary_table))
if (!is.null(loso_pbal_summary)) {
  cat("\n=== LOSO-CV (UNSEEN SITE) CUMULATIVE P-REMOVAL & P-BALANCE ===\n")
  print(as.data.frame(loso_pbal_summary))
}
cat("\n=== 59-PLOT SOIL INDICATOR SENSITIVITY TO 30-YR CUMULATIVE P-BALANCE ===\n")
print(legacy_summary)
cat("\nSUCCESS: data/pbalance_results.rds written.\n")
