# ==============================================================================
# Build Clean, Audited Master Datasets for STYCS P-Desorption Kinetics Paper
# ==============================================================================
# Outputs written to data/:
#   1. data/D_kin59_clean.rds         - 59 unique 2022 kinetic plots (5 sites)
#   2. data/D_soil_QI_clean.rds       - Unique (site, plot_nr, year) Q/I dataset
#   3. data/D_agro_clean.rds          - Clean 5-site TSP main-crop agronomic dataset
#   4. data/D_pbal_allcrops_clean.rds - Full 30-yr plot P-balance (incl. catch crops)
#   5. data/qi_ptf_summary.rds        - Fitted Freundlich Q/I models & LOSO-CV metrics
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readxl)
  library(lme4)
  library(lmerTest)
  library(performance)
})

# Resolve working directory safely (works from repo root or notebooks/)
root_dir <- if (file.exists("data/STYCS_data_2023_260511.xlsx")) "." else ".."
data_path <- function(f) file.path(root_dir, "data", f)

cat("=== 1. LOAD RAW SOURCES ===\n")
raw_xlsx <- read_excel(data_path("STYCS_data_2023_260511.xlsx"), sheet = 1, guess_max = 20000)
allP_ref <- readRDS(data_path("all_P.rds"))
RES_leg  <- readRDS(data_path("RES.rds"))
rel_raw  <- read.csv(data_path("release-Data.csv"), stringsAsFactors = FALSE)
iek_raw  <- read.csv(data_path("IEK.csv"), stringsAsFactors = FALSE)
ox_raw   <- read.csv(data_path("oxides_5sites.csv"), stringsAsFactors = FALSE)

# Option A sites: all 5 sites with 30-yr TSP field data + 2022 kinetics + oxides (incl. Demaria 2013 FAL=REC)
SITES_OPT_A <- c("ALT", "CAD", "ELL", "OEN", "REC")

# ------------------------------------------------------------------------------
# 2. CLEAN METEOSWISS WEATHER (Strictly exclude the 21 corrupted REH rows!)
# ------------------------------------------------------------------------------
weather_clean <- allP_ref %>%
  filter(site != "REH", !is.na(anavg_temp), !is.na(ansum_prec), !is.na(juvdev_temp), !is.na(juvdev_prec)) %>%
  select(site, year, stn, anavg_temp, ansum_prec, ansum_sun, juvdev_temp, juvdev_prec, juvdev_sun) %>%
  distinct(site, year, .keep_all = TRUE)

stopifnot(max(abs(weather_clean$juvdev_prec), na.rm = TRUE) < 2)
stopifnot(max(abs(weather_clean$juvdev_temp), na.rm = TRUE) < 5)
cat("Clean MeteoSwiss site-years:", nrow(weather_clean),
    "| juvdev_prec range:", paste(round(range(weather_clean$juvdev_prec), 2), collapse = " to "),
    "| juvdev_temp range:", paste(round(range(weather_clean$juvdev_temp), 2), collapse = " to "), "\n")

# Official Agroscope dry-matter reference yields (t/ha -> dt/ha) by site, year, crop_abr from all_P.rds
ref_yield_lookup <- allP_ref %>%
  filter(site != "REH", !is.na(ref_yield_dm)) %>%
  group_by(site, year, crop_abr) %>%
  summarise(Y_ref_DM = median(ref_yield_dm, na.rm = TRUE) * 10, .groups = "drop")

# Fallback crop-level median DM reference yield (dt/ha) if a site-year wasn't in all_P.rds
ref_yield_crop_med <- ref_yield_lookup %>%
  group_by(crop_abr) %>%
  summarise(Y_ref_DM_fallback = median(Y_ref_DM, na.rm = TRUE), .groups = "drop")

# ------------------------------------------------------------------------------
# 3. OXIDES (5 SITES) & DIRECT 2022 KINETIC PARAMETERS (59 UNIQUE PLOTS)
# ------------------------------------------------------------------------------
ox_site <- ox_raw %>%
  group_by(site) %>%
  summarise(
    Alox = mean(Alox),
    Feox = mean(Feox),
    Ald  = mean(Ald),
    Fed  = mean(Fed),
    Fe_cryst = mean(Fed - Feox),
    Fe_ratio = mean(Feox / Fed),
    .groups = "drop"
  )

# Extract Pv_labile (pre-wash readily soluble P, mg/L) per unique plot from release-Data.csv
site_name_map <- c(
  "Ruemlang" = "ALT", "Cadenazzo" = "CAD", "Ellighausen" = "ELL",
  "Oensingen" = "OEN", "Reckenholz" = "REC"
)
pv_labile_plot <- rel_raw %>%
  mutate(
    site = unname(site_name_map[Site]),
    treatment_ID = Treatment,
    rep = as.integer(Repetition)
  ) %>%
  group_by(site, treatment_ID, rep) %>%
  summarise(
    Pv_labile_mgL = mean(Pv_labile.mg.L., na.rm = TRUE),
    n_timepts = n(),
    .groups = "drop"
  )

kin59_base <- RES_leg$D %>%
  mutate(rep = as.integer(rep)) %>%
  select(site, treatment_ID, rep, k, PS, v0_kPS = kPS) %>%
  distinct(site, treatment_ID, rep, .keep_all = TRUE) %>%
  left_join(pv_labile_plot, by = c("site", "treatment_ID", "rep")) %>%
  left_join(ox_site, by = "site")

stopifnot(nrow(kin59_base) == 59)

# Site-mean kinetic rate constant k (justified by ANOVA: treatment p=0.093, site:treatment p=0.614)
k_site_summary <- kin59_base %>%
  group_by(site) %>%
  summarise(
    k_site_mean = mean(k, na.rm = TRUE),
    k_site_sd   = sd(k, na.rm = TRUE),
    ln_k_site   = mean(log(k), na.rm = TRUE),
    .groups = "drop"
  )

cat("\nDirectly measured site-mean k (min^-1) & oxides:\n")
print(as.data.frame(left_join(k_site_summary, ox_site, by = "site")))

# ------------------------------------------------------------------------------
# 4. CLEAN TSP FIELD DATA & STRICT WHOLE-PLANT P UPTAKE CALCULATION
# ------------------------------------------------------------------------------
# Helper for each harvest slot (yield in dt/ha DM, P conc in g/kg DM -> uptake in kg P/ha = Y * P / 10)
calc_slot <- function(y, p) {
  y_neg <- !is.na(y) & y < 0
  p_neg <- !is.na(p) & p < 0
  y_ok  <- ifelse(y_neg, NA_real_, y)
  p_ok  <- ifelse(p_neg, NA_real_, p)
  up_val   <- ifelse(!is.na(y_ok) & !is.na(p_ok), y_ok * p_ok / 10, 0)
  mismatch <- xor(!is.na(y_ok), !is.na(p_ok)) | y_neg | p_neg
  has_pair <- !is.na(y_ok) & !is.na(p_ok)
  list(y = y_ok, up = up_val, mismatch = mismatch, has_pair = has_pair)
}

# Clean TSP P1 trial (nested_trial == 12, main_ID == "P1") on Option A 5 sites
D_tsp <- raw_xlsx %>%
  mutate(
    site = gsub("STYCS_", "", LtE_name),
    site = ifelse(site == "REH", "REC", site),
    rep  = as.integer(replicate),
    plot_nr = as.integer(plot_nr),
    soil_0_20_P_CO2 = soil_0_20_P_test * 0.155,
    fert_P_tot = fert_P2O5_tot / 2.291,
    P_up_norm  = fert_P2O5_NORM / 2.291
  ) %>%
  filter(
    nested_trial == 12,
    main_ID == "P1",
    site %in% SITES_OPT_A,
    !is.na(year)
  )

# Compute strict whole-plant yield and P uptake slot-by-slot
s_mp1 <- calc_slot(D_tsp$harv1_mp_yield_DM, D_tsp$P_harv1_mp)
s_mp2 <- calc_slot(D_tsp$harv2_mp_yield_DM, D_tsp$P_harv2_mp)
s_mp3 <- calc_slot(D_tsp$harv3_mp_yield_DM, D_tsp$P_harv3_mp)
s_mp4 <- calc_slot(D_tsp$harv4_mp_yield_DM, D_tsp$P_harv4_mp)
s_mp5 <- calc_slot(D_tsp$harv5_mp_yield_DM, D_tsp$P_harv5_mp)
s_mp6 <- calc_slot(D_tsp$harv6_mp_yield_DM, D_tsp$P_harv6_mp)
s_bp1 <- calc_slot(D_tsp$harv1_bp1_yield_DM, D_tsp$P_harv1_bp1)
s_bp2 <- calc_slot(D_tsp$harv1_bp2_yield_DM, D_tsp$P_harv1_bp2)

# Potato (KA) haulm yield (bp1) was never weighed on any of the 600 plots -> tuber-only harvested uptake
bp1_mismatch <- ifelse(D_tsp$crop_abr == "KA", FALSE, s_bp1$mismatch)
bp1_up_eff   <- ifelse(D_tsp$crop_abr == "KA", 0, s_bp1$up)

any_up_mismatch <- s_mp1$mismatch | s_mp2$mismatch | s_mp3$mismatch | s_mp4$mismatch |
                   s_mp5$mismatch | s_mp6$mismatch | bp1_mismatch   | s_bp2$mismatch
any_valid_pair  <- s_mp1$has_pair | s_mp2$has_pair | s_mp3$has_pair | s_mp4$has_pair |
                   s_mp5$has_pair | s_mp6$has_pair | (D_tsp$crop_abr != "KA" & s_bp1$has_pair) | s_bp2$has_pair

# Strict main-product DM yield (dt/ha): if a multi-cut crop (e.g. KW) has P measured on a cut without yield,
# flag total annual_yield_mp_DM as NA so partial-year cuts are not modeled as full-year yields!
any_mp_y_missing_when_p <- (is.na(s_mp1$y) & !is.na(D_tsp$P_harv1_mp)) |
                           (is.na(s_mp2$y) & !is.na(D_tsp$P_harv2_mp)) |
                           (is.na(s_mp3$y) & !is.na(D_tsp$P_harv3_mp)) |
                           (is.na(s_mp4$y) & !is.na(D_tsp$P_harv4_mp)) |
                           (is.na(s_mp5$y) & !is.na(D_tsp$P_harv5_mp)) |
                           (is.na(s_mp6$y) & !is.na(D_tsp$P_harv6_mp))
any_mp_y_present <- !is.na(s_mp1$y) | !is.na(s_mp2$y) | !is.na(s_mp3$y) |
                    !is.na(s_mp4$y) | !is.na(s_mp5$y) | !is.na(s_mp6$y)

mp_y_sum <- replace_na(s_mp1$y, 0) + replace_na(s_mp2$y, 0) + replace_na(s_mp3$y, 0) +
            replace_na(s_mp4$y, 0) + replace_na(s_mp5$y, 0) + replace_na(s_mp6$y, 0)

bp_y_sum <- ifelse(D_tsp$crop_abr == "KA", 0, replace_na(s_bp1$y, 0) + replace_na(s_bp2$y, 0))

n_cuts_mp <- (!is.na(s_mp1$y)) + (!is.na(s_mp2$y)) + (!is.na(s_mp3$y)) +
             (!is.na(s_mp4$y)) + (!is.na(s_mp5$y)) + (!is.na(s_mp6$y))

D_tsp <- D_tsp %>%
  mutate(
    n_cuts_mp = n_cuts_mp,
    annual_yield_mp_DM = ifelse(!any_mp_y_present | any_mp_y_missing_when_p | mp_y_sum <= 0, NA_real_, mp_y_sum),
    annual_yield_bp_DM = ifelse(bp_y_sum <= 0, NA_real_, bp_y_sum),
    annual_P_uptake_raw = ifelse(
      any_up_mismatch | !any_valid_pair,
      NA_real_,
      s_mp1$up + s_mp2$up + s_mp3$up + s_mp4$up + s_mp5$up + s_mp6$up + bp1_up_eff + s_bp2$up
    ),
    annual_P_uptake_raw = ifelse(!is.na(annual_P_uptake_raw) & annual_P_uptake_raw <= 0, NA_real_, annual_P_uptake_raw),
    # Forensic outlier exclusion: OEN 2017 KA ICP-OES tuber digest spike (P 3.5x, K 2.4x, Ca 1.8x, Mg 1.5x while DM/N/Ash normal)
    uptake_flag = case_when(
      site == "OEN" & year == 2017 & crop_abr == "KA" ~ "excluded_OEN_2017_KA_ICP_outlier",
      any_up_mismatch ~ "excluded_incomplete_or_negative_fraction",
      !any_valid_pair ~ "excluded_no_harvest_data",
      TRUE ~ "valid"
    ),
    annual_P_uptake = ifelse(uptake_flag == "valid", annual_P_uptake_raw, NA_real_),
    annual_P_balance = fert_P_tot - annual_P_uptake
  )

cat("\n=== STRICT UPTAKE QC SUMMARY (5-site TSP, all crop rows) ===\n")
print(table(D_tsp$uptake_flag))

# ------------------------------------------------------------------------------
# 5. DEDUPLICATED SOIL Q(I) DATASET & FREUNDLICH BUFFER CAPACITY (b, 1/b)
# ------------------------------------------------------------------------------
# Deduplicate to 1 soil record per (site, plot_nr, year) — no double-counting catch-crop rows!
D_soil_QI <- D_tsp %>%
  filter(!is.na(soil_0_20_P_CO2), soil_0_20_P_CO2 > 0,
         !is.na(soil_0_20_P_AAE10), soil_0_20_P_AAE10 > 0) %>%
  arrange(site, plot_nr, year, desc(!is.na(fert_P2O5_NORM))) %>%
  distinct(site, plot_nr, year, .keep_all = TRUE) %>%
  left_join(weather_clean, by = c("site", "year")) %>%
  left_join(ox_site, by = "site") %>%
  left_join(k_site_summary, by = "site") %>%
  # Impute missing rolling soil properties strictly within-site (only for stable pedological traits)
  group_by(site) %>%
  mutate(
    clay_clean = ifelse(is.na(rollMean_soil_0_20_clay), median(soil_0_20_clay, na.rm = TRUE), rollMean_soil_0_20_clay),
    silt_clean = ifelse(is.na(rollMean_soil_0_20_silt), median(soil_0_20_silt, na.rm = TRUE), rollMean_soil_0_20_silt),
    pH_clean   = ifelse(is.na(rollMean_soil_0_20_pH_H2O), median(soil_0_20_pH_H2O, na.rm = TRUE), rollMean_soil_0_20_pH_H2O),
    Corg_clean = ifelse(is.na(rollMean_soil_0_20_Corg), median(soil_0_20_Corg, na.rm = TRUE), rollMean_soil_0_20_Corg),
    Ca_clean   = ifelse(is.na(rollMean_soil_0_20_Ca_AAE10), median(soil_0_20_Ca_AAE10, na.rm = TRUE), rollMean_soil_0_20_Ca_AAE10)
  ) %>%
  ungroup() %>%
  mutate(
    ln_Q = log(soil_0_20_P_AAE10),
    ln_I = log(soil_0_20_P_CO2),
    z_ln_clay = as.numeric(scale(log(clay_clean))),
    z_pH      = as.numeric(scale(pH_clean)),
    z_ln_Corg = as.numeric(scale(log(Corg_clean))),
    z_ln_Ca   = as.numeric(scale(log(Ca_clean))),
    z_Fe_cryst = as.numeric(scale(Fe_cryst)),
    z_Alox    = as.numeric(scale(Alox))
  )

cat("\n=== FITTING FREUNDLICH Q(I) ISOTHERM (5 sites, unique plot-years, n =", nrow(D_soil_QI), ") ===\n")
# Model 1: Site-varying Freundlich isotherm (random intercept & slope by site + plot intercept)
# Guarantees physically faithful site-specific 1/n and Kf without linear-interaction extrapolation artifacts!
qi_mod_site <- lmer(
  ln_Q ~ ln_I + (1 + ln_I | site) + (1 | site:plot_nr),
  data = D_soil_QI
)

# Model 2: Continuous soil-property PTF for Q(I) (evaluated via LOSO-CV too!)
qi_mod_ptf <- lmer(
  ln_Q ~ ln_I * (z_ln_clay + z_pH + z_ln_Corg + z_ln_Ca) + (1 | site:plot_nr),
  data = D_soil_QI
)

# Model 3: Geochemical Q(I) PTF replacing clay with Fe_cryst & Alox
qi_mod_geo <- lmer(
  ln_Q ~ ln_I * (z_Fe_cryst + z_Alox + z_pH + z_ln_Corg + z_ln_Ca) + (1 | site:plot_nr),
  data = D_soil_QI
)

# Extract per-site exact Freundlich parameters (Kf, inv_n = 1/n) from qi_mod_site
fe_s <- fixef(qi_mod_site)
re_s <- ranef(qi_mod_site)$site
site_freundlich <- data.frame(
  site = rownames(re_s),
  ln_Kf_site = fe_s["(Intercept)"] + re_s[, "(Intercept)"],
  inv_n_site = fe_s["ln_I"] + re_s[, "ln_I"],
  stringsAsFactors = FALSE
) %>% mutate(Kf_site = exp(ln_Kf_site))

cat("Site-specific Freundlich parameters (Q = Kf * I^(1/n)):\n")
print(site_freundlich)

# Also extract PTF fixed-effect Freundlich predictions (properly extracting "(Intercept)"!)
cf_p <- fixef(qi_mod_ptf)
get_cf <- function(cf, nm) if (nm %in% names(cf)) unname(cf[nm]) else 0
get_int <- function(cf, v1, v2) {
  n1 <- paste0(v1, ":", v2); n2 <- paste0(v2, ":", v1)
  if (n1 %in% names(cf)) return(unname(cf[n1]))
  if (n2 %in% names(cf)) return(unname(cf[n2]))
  0
}

D_soil_QI <- D_soil_QI %>%
  left_join(site_freundlich, by = "site") %>%
  mutate(
    # Exact analytical PBC from site-specific Freundlich isotherm: b = dQ/dI = Kf * (1/n) * I^(1/n - 1)
    b_site     = Kf_site * inv_n_site * (soil_0_20_P_CO2^(inv_n_site - 1)),
    inv_b_site = 1 / b_site,

    # Analytical PBC from continuous PTF (fixed effects only — generalizes to unseen sites!)
    inv_n_ptf = get_cf(cf_p, "ln_I") +
                get_int(cf_p, "ln_I", "z_ln_clay") * z_ln_clay +
                get_int(cf_p, "ln_I", "z_pH")      * z_pH +
                get_int(cf_p, "ln_I", "z_ln_Corg") * z_ln_Corg +
                get_int(cf_p, "ln_I", "z_ln_Ca")   * z_ln_Ca,
    ln_Kf_ptf = get_cf(cf_p, "(Intercept)") +
                get_cf(cf_p, "z_ln_clay") * z_ln_clay +
                get_cf(cf_p, "z_pH")      * z_pH +
                get_cf(cf_p, "z_ln_Corg") * z_ln_Corg +
                get_cf(cf_p, "z_ln_Ca")   * z_ln_Ca,
    b_ptf     = exp(ln_Kf_ptf) * inv_n_ptf * (soil_0_20_P_CO2^(inv_n_ptf - 1)),
    inv_b_ptf = 1 / b_ptf
  )

# CRITICAL SANITY ASSERTIONS: 100% strictly positive slopes & buffer capacities!
stopifnot(all(D_soil_QI$inv_n_site > 0))
stopifnot(all(D_soil_QI$b_site > 0))
stopifnot(all(D_soil_QI$inv_n_ptf > 0))
stopifnot(all(D_soil_QI$b_ptf > 0))

cat("\nSanity check on Freundlich buffer power (ZERO negative/exploding values!):\n")
cat("  inv_n_ptf range:", paste(round(range(D_soil_QI$inv_n_ptf), 3), collapse = " to "), "\n")
cat("  b_ptf     range:", paste(round(range(D_soil_QI$b_ptf), 2), collapse = " to "), "\n")
cat("  inv_b_ptf range:", paste(round(range(D_soil_QI$inv_b_ptf), 5), collapse = " to "), "\n")
cat("  b_site    range:", paste(round(range(D_soil_QI$b_site), 2), collapse = " to "), "\n")

# Evaluate Q(I) PTFs via LOSO-CV
eval_qi_loso <- function(fml, df, label) {
  m_all <- lmer(fml, data = df)
  r2_all <- performance::r2_nakagawa(m_all)
  preds <- rep(NA_real_, nrow(df))
  for (s in unique(df$site)) {
    mf <- lmer(fml, data = df %>% filter(site != s))
    preds[df$site == s] <- predict(mf, newdata = df %>% filter(site == s), re.form = NA)
  }
  rmse_loso <- sqrt(mean((df$ln_Q - preds)^2))
  r2_loso <- 1 - sum((df$ln_Q - preds)^2) / sum((df$ln_Q - mean(df$ln_Q))^2)
  data.frame(
    Model = label,
    R2_marg = round(as.numeric(r2_all$R2_marginal), 3),
    R2_cond = round(as.numeric(r2_all$R2_conditional), 3),
    LOSO_R2 = round(r2_loso, 3),
    LOSO_RMSE_ln = round(rmse_loso, 3),
    AIC = round(AIC(m_all), 1)
  )
}

qi_metrics <- bind_rows(
  eval_qi_loso(ln_Q ~ ln_I + (1 | site:plot_nr), D_soil_QI, "Null Freundlich (I only)"),
  eval_qi_loso(ln_Q ~ ln_I * (z_ln_clay + z_pH + z_ln_Corg + z_ln_Ca) + (1 | site:plot_nr), D_soil_QI, "Agronomic Q(I) PTF"),
  eval_qi_loso(ln_Q ~ ln_I * (z_Fe_cryst + z_Alox + z_pH + z_ln_Corg + z_ln_Ca) + (1 | site:plot_nr), D_soil_QI, "Geochemical Q(I) PTF (Fe_cryst + Alox)")
)
cat("\nQ(I) Model & LOSO-CV Summary:\n")
print(qi_metrics)

# ------------------------------------------------------------------------------
# 6. GRUD SUPPLY CLASS MULTIPLIERS (Official Swiss GRUD CO2 & AAE10 Tables)
# ------------------------------------------------------------------------------
grud_co2_matrix <- matrix(c(
  1.5, 1.5, 1.5, 1.4, 1.2, 1.4, 1.4, 1.3, 1.2, 1.1, 1.2, 1.2, 1.1, 1.0, 1.0,
  1.0, 1.0, 1.0, 1.0, 0.8, 1.0, 1.0, 1.0, 0.8, 0.6, 1.0, 1.0, 0.8, 0.6, 0.0,
  1.0, 0.8, 0.6, 0.0, 0.0, 0.8, 0.8, 0.4, 0.0, 0.0, 0.8, 0.6, 0.0, 0.0, 0.0,
  0.6, 0.4, 0.0, 0.0, 0.0, 0.6, 0.4, 0.0, 0.0, 0.0, 0.4, 0.0, 0.0, 0.0, 0.0,
  0.4, 0.0, 0.0, 0.0, 0.0, 0.4, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
  0.0, 0.0, 0.0, 0.0, 0.0
), ncol = 5, byrow = TRUE)

get_grud_co2 <- Vectorize(function(p_val, clay) {
  if (is.na(p_val) || is.na(clay)) return(NA_real_)
  clay_idx <- min(5, max(1, floor(clay / 10) + 1))
  thresholds <- c(0.15, 0.46, 0.77, 1.08, 1.39, 1.70, 2.01, 2.32, 2.63, 2.94, 3.25, 3.56, 3.88, 4.19, 4.50)
  row_idx <- which(p_val <= thresholds)[1]
  if (is.na(row_idx)) row_idx <- 16
  grud_co2_matrix[row_idx, clay_idx]
})

grud_aae_matrix <- matrix(c(
  1.5, 1.5, 1.5, 1.4, 1.4,
  1.5, 1.5, 1.4, 1.4, 1.2,
  1.5, 1.4, 1.4, 1.2, 1.2,
  1.4, 1.4, 1.2, 1.2, 1.2,
  1.4, 1.2, 1.2, 1.2, 1.0,
  1.2, 1.2, 1.2, 1.0, 1.0,
  1.2, 1.2, 1.0, 1.0, 1.0,
  1.2, 1.0, 1.0, 1.0, 1.0,
  1.0, 1.0, 1.0, 1.0, 1.0,
  1.0, 1.0, 1.0, 1.0, 1.0,
  1.0, 1.0, 1.0, 1.0, 0.8,
  1.0, 1.0, 1.0, 0.8, 0.8,
  1.0, 1.0, 0.8, 0.8, 0.8,
  1.0, 0.8, 0.8, 0.8, 0.6,
  0.8, 0.8, 0.8, 0.6, 0.6,
  0.8, 0.8, 0.6, 0.6, 0.6,
  0.8, 0.6, 0.6, 0.6, 0.4,
  0.6, 0.6, 0.6, 0.4, 0.4,
  0.6, 0.6, 0.4, 0.4, 0.4,
  0.6, 0.4, 0.4, 0.4, 0.0,
  0.4, 0.4, 0.4, 0.0, 0.0,
  0.4, 0.4, 0.0, 0.0, 0.0,
  0.4, 0.0, 0.0, 0.0, 0.0,
  0.0, 0.0, 0.0, 0.0, 0.0,
  0.0, 0.0, 0.0, 0.0, 0.0,
  0.0, 0.0, 0.0, 0.0, 0.0
), ncol = 5, byrow = TRUE)

get_grud_aae <- Vectorize(function(p_val, clay) {
  if (is.na(p_val) || is.na(clay)) return(NA_real_)
  clay_idx <- min(5, max(1, floor(clay / 10) + 1))
  thresholds <- seq(4.9, 124.9, by = 5)
  row_idx <- which(p_val <= thresholds)[1]
  if (is.na(row_idx)) row_idx <- 26
  grud_aae_matrix[row_idx, clay_idx]
})

# ------------------------------------------------------------------------------
# 7. BUILD CLEAN 5-SITE MAIN-CROP AGRONOMIC DATASET (D_agro_clean.rds)
# ------------------------------------------------------------------------------
crop_english_map <- c(
  "WW" = "Wheat",        # Winter Wheat
  "SW" = "Wheat",        # Spring Wheat (combined with WW as Wheat; WS is NOT wheat!)
  "WG" = "WinterBarley",
  "KM" = "GrainMaize",
  "SM" = "SilageMaize",
  "KA" = "Potato",
  "KW" = "Ley",
  "RA" = "Rapeseed",
  "SJ" = "Soybean",
  "FR" = "FodderBeet",
  "ZR" = "SugarBeet"
)

soil_join_cols <- D_soil_QI %>%
  select(site, plot_nr, year, clay_clean, silt_clean, pH_clean, Corg_clean, Ca_clean,
         b_site, inv_b_site, b_ptf, inv_b_ptf, inv_n_site, inv_n_ptf, Kf_site, ln_Kf_ptf)

D_agro <- D_tsp %>%
  # Strictly main arable crops with official GRUD norms (excludes ZF catch crops, establishment-yr KW, WS cabbage, CH)
  filter(
    crop_abr %in% names(crop_english_map),
    !is.na(fert_P2O5_NORM),
    !(crop_abr == "KW" & n_cuts_mp < 4)
  ) %>%
  mutate(crop = unname(crop_english_map[crop_abr])) %>%
  left_join(weather_clean, by = c("site", "year")) %>%
  left_join(soil_join_cols, by = c("site", "plot_nr", "year")) %>%
  left_join(ref_yield_lookup, by = c("site", "year", "crop_abr")) %>%
  left_join(ref_yield_crop_med, by = "crop_abr") %>%
  left_join(ox_site, by = "site") %>%
  left_join(k_site_summary, by = "site") %>%
  mutate(
    Y_ref_DM  = ifelse(is.na(Y_ref_DM), Y_ref_DM_fallback, Y_ref_DM),
    Class_CO2 = get_grud_co2(soil_0_20_P_CO2, clay_clean),
    Class_AAE = get_grud_aae(soil_0_20_P_AAE10, clay_clean)
  ) %>%
  # Drop rows missing core predictors (e.g. 1989/2023/2024 lacking STP or weather)
  filter(
    !is.na(soil_0_20_P_CO2), soil_0_20_P_CO2 > 0,
    !is.na(soil_0_20_P_AAE10), soil_0_20_P_AAE10 > 0,
    !is.na(juvdev_temp), !is.na(juvdev_prec),
    !is.na(inv_b_ptf), !is.na(ln_k_site),
    !is.na(fert_N_tot), !is.na(Y_ref_DM), !is.na(P_up_norm),
    !is.na(Class_CO2), !is.na(Class_AAE)
  )

# Assert ZERO duplicate (site, plot_nr, year) rows in the main-crop modeling table!
n_dups <- D_agro %>% count(site, plot_nr, year) %>% filter(n > 1) %>% nrow()
cat("\nDuplicate (site, plot_nr, year) rows in D_agro:", n_dups, "\n")
stopifnot(n_dups == 0)

# Standardize ALL continuous covariates identically (mean = 0, SD = 1) on D_agro!
# Fixed reference intensity I_ref = 0.5 mg P/kg P_CO2 decouples intrinsic soil buffering b(I_ref)
# from plot-level P_CO2 concentration (eliminating b(I) <-> Hill curve steepening confounding!).
# Also compute Demaria et al. (2013, Table 5) AAE10-free isotopic differential buffer capacity:
#   Cp = 0.327 * P_CO2 (Demaria et al. 2005, Table 2; R2 = 0.981 across all 5 STYCS sites)
#   a = -6.16 + 1.16 * pH + 0.083 * Fed;  b_exp = 0.542 - 0.319 * ln(Fed)
#   R/r1min = a * Cp^(b_exp);  b_iek_diff = d(E_1min)/d(Cp) = 10 * (1 + b_exp) * (R/r1min)
I_REF_CO2 <- 0.5
D_agro <- D_agro %>%
  mutate(
    # Unconfounded intrinsic routine buffer capacity evaluated at fixed I_ref = 0.5 mg P/kg
    b_ptf_ref     = b_ptf * (I_REF_CO2 / soil_0_20_P_CO2)^(inv_n_ptf - 1),
    inv_b_ptf_ref = 1 / b_ptf_ref,
    b_site_ref    = b_site * (I_REF_CO2 / soil_0_20_P_CO2)^(inv_n_site - 1),
    inv_b_site_ref = 1 / b_site_ref,

    # Demaria (2013) isotopic buffer: both concentration-dependent and fixed-I_ref versions
    Cp_est_dem13  = 0.327 * soil_0_20_P_CO2,
    a_dem13       = -6.16 + 1.16 * pH_clean + 0.083 * Fed,
    bexp_dem13    =  0.542 - 0.319 * log(Fed),
    R_r1_dem13    = a_dem13 * (Cp_est_dem13^bexp_dem13),
    b_iek_diff    = 10 * (1 + bexp_dem13) * R_r1_dem13,
    inv_b_iek     = 1 / b_iek_diff,
    b_iek_ref     = 10 * (1 + bexp_dem13) * a_dem13 * ((0.327 * I_REF_CO2)^bexp_dem13),
    inv_b_iek_ref = 1 / b_iek_ref
  )

stopifnot(
  all(!is.na(D_agro$b_ptf_ref) & D_agro$b_ptf_ref > 0),
  all(!is.na(D_agro$b_iek_diff) & D_agro$a_dem13 > 0 & D_agro$b_iek_diff > 0),
  all(!is.na(D_agro$b_iek_ref) & D_agro$b_iek_ref > 0)
)
cat(sprintf("Fixed-I_ref (0.5 mg/kg) b_ptf_ref: %.2f to %.2f | b_iek_ref: %.2f to %.2f L/kg | r(log inv_b_ref, log inv_b_iek_ref) = %.3f\n",
            min(D_agro$b_ptf_ref), max(D_agro$b_ptf_ref),
            min(D_agro$b_iek_ref), max(D_agro$b_iek_ref),
            cor(log(D_agro$inv_b_ptf_ref), log(D_agro$inv_b_iek_ref))))

D_agro <- D_agro %>%
  mutate(
    z_pH               = as.numeric(scale(pH_clean)),
    z_ln_clay          = as.numeric(scale(log(clay_clean))),
    z_ln_Corg          = as.numeric(scale(log(Corg_clean))),
    z_ln_Ca            = as.numeric(scale(log(Ca_clean))),
    z_fert_N           = as.numeric(scale(fert_N_tot)),
    z_juv_temp         = as.numeric(scale(juvdev_temp)),
    z_juv_prec         = as.numeric(scale(juvdev_prec)),
    z_an_temp          = as.numeric(scale(anavg_temp)),
    z_an_prec          = as.numeric(scale(ansum_prec)),
    z_ln_inv_b         = as.numeric(scale(log(inv_b_ptf))),
    z_ln_inv_b_s       = as.numeric(scale(log(inv_b_site))),
    z_ln_inv_b_iek     = as.numeric(scale(log(inv_b_iek))),
    z_ln_inv_b_ref     = as.numeric(scale(log(inv_b_ptf_ref))),
    z_ln_inv_b_iek_ref = as.numeric(scale(log(inv_b_iek_ref))),
    z_ln_k_site        = as.numeric(scale(ln_k_site)),
    z_Fe_cryst         = as.numeric(scale(Fe_cryst)),
    z_Fed              = as.numeric(scale(Fed)),
    z_Alox             = as.numeric(scale(Alox)),
    crop   = factor(crop),
    site   = factor(site),
    year_f = factor(year),
    plot_f = factor(paste0(site, "_", plot_nr))
  )

cat("\n=== D_agro_clean.rds FINAL AUDIT ===\n")
cat("Total main-crop rows:", nrow(D_agro),
    "| Valid Yield:", sum(!is.na(D_agro$annual_yield_mp_DM)),
    "| Valid Strict Uptake:", sum(!is.na(D_agro$annual_P_uptake)), "\n")
cat("Sites x Years:\n")
print(D_agro %>% group_by(site) %>% summarise(
  n = n(), yr_min = min(year), yr_max = max(year),
  n_Y = sum(!is.na(annual_yield_mp_DM)), n_U = sum(!is.na(annual_P_uptake)), .groups = "drop"
) %>% as.data.frame())

cat("\nCrops summary in D_agro_clean (units: Yield dt/ha DM, Uptake kg P/ha):\n")
print(D_agro %>% group_by(crop) %>% summarise(
  n = n(), n_sites = n_distinct(site),
  n_Y = sum(!is.na(annual_yield_mp_DM)),
  Y_med = round(median(annual_yield_mp_DM, na.rm = TRUE), 1),
  Yref_med = round(median(Y_ref_DM, na.rm = TRUE), 1),
  n_U = sum(!is.na(annual_P_uptake)),
  U_med = round(median(annual_P_uptake, na.rm = TRUE), 1),
  Unorm_med = round(median(P_up_norm, na.rm = TRUE), 1),
  .groups = "drop"
) %>% as.data.frame())

cat("\nStandardized covariate ranges (ALL should be well-behaved, roughly -3 to +3):\n")
z_cols <- c("z_pH", "z_ln_clay", "z_ln_Corg", "z_ln_Ca", "z_fert_N",
            "z_juv_temp", "z_juv_prec", "z_ln_inv_b_ref", "z_ln_inv_b_iek_ref", "z_ln_k_site")
for (zc in z_cols) {
  v <- D_agro[[zc]]
  cat(sprintf("  %-13s: mean=%6.3f | sd=%5.3f | min=%6.2f | max=%6.2f\n",
      zc, mean(v), sd(v), min(v), max(v)))
}

# ------------------------------------------------------------------------------
# 8. BUILD 30-YEAR CUMULATIVE P-BALANCE TABLE (ALL CROPS INCL. CATCH CROPS)
#    AND ATTACH TO D_kin59_clean.rds
# ------------------------------------------------------------------------------
# Aggregate per (site, plot_nr, treatment_ID, rep, year) first so main + ZF catch crop sum cleanly
D_pbal_yr <- D_tsp %>%
  filter(year >= 1990, year <= 2023) %>%
  group_by(site, plot_nr, treatment_ID, rep, year) %>%
  summarise(
    # Fertilizer is applied once per main crop (ZF rows have fert_P_tot = NA)
    fert_P_yr = if (all(is.na(fert_P_tot))) NA_real_ else sum(fert_P_tot, na.rm = TRUE),
    # Strict: if ANY crop harvested on that plot-year has NA uptake, mark the plot-year uptake NA
    # (except if a catch crop had no harvest at all)
    n_crops_yr = n(),
    any_up_na = any(is.na(annual_P_uptake)),
    P_up_yr   = if (any(is.na(annual_P_uptake))) NA_real_ else sum(annual_P_uptake),
    P_bal_yr  = fert_P_yr - P_up_yr,
    .groups = "drop"
  )

D_pbal_plot <- D_pbal_yr %>%
  group_by(site, plot_nr, treatment_ID, rep) %>%
  summarise(
    n_yrs_total = n(),
    n_yrs_complete_bal = sum(!is.na(P_bal_yr)),
    Cum_fert_P = sum(fert_P_yr[!is.na(P_bal_yr)]),
    Cum_P_up   = sum(P_up_yr[!is.na(P_bal_yr)]),
    Cum_P_bal  = sum(P_bal_yr, na.rm = TRUE),
    Mean_annual_P_bal = mean(P_bal_yr, na.rm = TRUE),
    .groups = "drop"
  )

cat("\n=== 30-YEAR CUMULATIVE P-BALANCE SUMMARY BY SITE & TREATMENT (kg P/ha) ===\n")
print(D_pbal_plot %>% filter(treatment_ID %in% c("P0", "P100", "P166")) %>%
  group_by(site, treatment_ID) %>% summarise(
    n_plots = n(), yrs_ok = round(mean(n_yrs_complete_bal), 1),
    Cum_fert = round(mean(Cum_fert_P), 0), Cum_up = round(mean(Cum_P_up), 0),
    Cum_bal = round(mean(Cum_P_bal), 0), Mean_yr_bal = round(mean(Mean_annual_P_bal), 1),
    .groups = "drop"
  ) %>% as.data.frame())

# Enrich kin59 with 2022/latest soil properties + cumulative P balance + IEK (1998)
soil_latest <- D_soil_QI %>%
  group_by(site, treatment_ID, rep) %>%
  arrange(year) %>%
  summarise(
    pH_mean = mean(pH_clean, na.rm = TRUE),
    clay_mean = mean(clay_clean, na.rm = TRUE),
    silt_mean = mean(silt_clean, na.rm = TRUE),
    Corg_mean = mean(Corg_clean, na.rm = TRUE),
    Ca_mean = mean(Ca_clean, na.rm = TRUE),
    P_CO2_latest = last(soil_0_20_P_CO2),
    P_AAE_latest = last(soil_0_20_P_AAE10),
    b_latest = last(b_site),
    inv_b_latest = last(inv_b_site),
    .groups = "drop"
  )

D_kin59_clean <- kin59_base %>%
  left_join(soil_latest, by = c("site", "treatment_ID", "rep")) %>%
  left_join(D_pbal_plot %>% select(site, treatment_ID, rep, n_yrs_complete_bal, Cum_fert_P, Cum_P_up, Cum_P_bal, Mean_annual_P_bal),
            by = c("site", "treatment_ID", "rep"))

# ------------------------------------------------------------------------------
# 9. SAVE CLEAN OUTPUTS
# ------------------------------------------------------------------------------
saveRDS(D_kin59_clean, data_path("D_kin59_clean.rds"))
saveRDS(D_soil_QI,     data_path("D_soil_QI_clean.rds"))
saveRDS(D_agro,        data_path("D_agro_clean.rds"))
saveRDS(list(yearly = D_pbal_yr, plot = D_pbal_plot), data_path("D_pbal_allcrops_clean.rds"))
saveRDS(list(
  site_freundlich = site_freundlich,
  qi_metrics = qi_metrics,
  qi_mod_site_fixef = fixef(qi_mod_site),
  qi_mod_ptf_fixef  = fixef(qi_mod_ptf),
  qi_mod_geo_fixef  = fixef(qi_mod_geo)
), data_path("qi_ptf_summary.rds"))

cat("\nSUCCESS: Clean datasets written to data/:\n")
cat("  - data/D_kin59_clean.rds         (", nrow(D_kin59_clean), "rows)\n")
cat("  - data/D_soil_QI_clean.rds       (", nrow(D_soil_QI), "rows)\n")
cat("  - data/D_agro_clean.rds          (", nrow(D_agro), "rows)\n")
cat("  - data/D_pbal_allcrops_clean.rds (", nrow(D_pbal_plot), "plots)\n")
cat("  - data/qi_ptf_summary.rds\n")
