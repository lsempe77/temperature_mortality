#!/usr/bin/env Rscript
# =============================================================================
# 04f: TEST WHETHER AC PENETRATION MODIFIES HEAT-MORTALITY ASSOCIATIONS
# =============================================================================
# Uses state-level AC ownership (PNAD 2022) merged to intermediate regions
# Tests AC as predictor of heat RR in meta-regression

suppressPackageStartupMessages({
  library(mixmeta)
  library(jsonlite)
})

cat(strrep("=", 70), "\n")
cat("04f: AC PENETRATION META-REGRESSION\n")
cat(strrep("=", 70), "\n\n")

# ---- Load existing meta-regression data ----
data_path <- file.path("results", "interaction_metareg_data_intermediate.csv")
df <- read.csv(data_path, stringsAsFactors = FALSE)
cat("Loaded", nrow(df), "region-sex observations\n")

# ---- Load AC data ----
ac_path <- file.path("..", "phase0_data_prep", "covariates", "results", 
                       "ac_ownership_by_state.csv")
ac <- read.csv(ac_path, stringsAsFactors = FALSE)
cat("Loaded AC data for", nrow(ac), "states\n\n")

# ---- Map intermediate region codes to states ----
# First 2 digits of region_code = state code
state_code_map <- data.frame(
  state_code = c(11,12,13,14,15,16,17,
                 21,22,23,24,25,26,27,28,29,
                 31,32,33,35,
                 41,42,43,
                 50,51,52,53),
  state = c('RO','AC','AM','RR','PA','AP','TO',
            'MA','PI','CE','RN','PB','PE','AL','SE','BA',
            'MG','ES','RJ','SP',
            'PR','SC','RS',
            'MS','MT','GO','DF'),
  stringsAsFactors = FALSE
)

# Extract state code from region code
df$state_code <- as.integer(substr(as.character(df$region_code), 1, 2))
df <- merge(df, state_code_map, by = "state_code", all.x = TRUE)
df <- merge(df, ac[, c("state", "ac_pct_2022")], by = "state", all.x = TRUE)

cat("After merging: ", sum(!is.na(df$ac_pct_2022)), "obs with AC data,",
    sum(is.na(df$ac_pct_2022)), "missing\n\n")

# Standardize AC
df$ac_z <- scale(df$ac_pct_2022)[,1]

# ---- Descriptive: AC by region ----
cat("AC ownership by macro-region:\n")
cat(strrep("-", 50), "\n")
agg <- aggregate(ac_pct_2022 ~ macro_region, data = df, 
                 FUN = function(x) round(mean(x, na.rm=TRUE), 1))
print(agg)

cat("\nCorrelations with AC:\n")
cat("  AC vs HDI:    r =", round(cor(df$ac_pct_2022, df$hdi, use="complete"), 3), "\n")
cat("  AC vs GDP:    r =", round(cor(df$ac_pct_2022, df$gdp, use="complete"), 3), "\n")
cat("  AC vs Urban:  r =", round(cor(df$ac_pct_2022, df$urbanization_rate, use="complete"), 3), "\n")
cat("  AC vs log(RR heat):  r =", round(cor(df$ac_pct_2022, df$log_rr_heat, use="complete"), 3), "\n")
cat("  AC vs log(RR cold):  r =", round(cor(df$ac_pct_2022, df$log_rr_cold, use="complete"), 3), "\n")

# ---- Model 1: AC alone predicts heat RR ----
cat("\n", strrep("=", 70), "\n")
cat("MODEL 1: Heat ~ AC (bivariate)\n")
cat(strrep("=", 70), "\n")
m1_heat <- mixmeta(log_rr_heat ~ ac_z, S = se_heat^2, data = df, method = "reml")
cat("\n")
print(summary(m1_heat))

# ---- Model 2: AC + sex ----
cat("\n", strrep("=", 70), "\n")
cat("MODEL 2: Heat ~ AC + sex\n")
cat(strrep("=", 70), "\n")
m2_heat <- mixmeta(log_rr_heat ~ ac_z + female, S = se_heat^2, data = df, method = "reml")
cat("\n")
print(summary(m2_heat))

# ---- Model 3: AC + sex + deprivation + region ----
cat("\n", strrep("=", 70), "\n")
cat("MODEL 3: Heat ~ AC + sex + deprivation + region\n")
cat(strrep("=", 70), "\n")
m3_heat <- mixmeta(log_rr_heat ~ ac_z + female + deprivation_z + 
                     relevel(factor(macro_region), ref="Southeast"),
                   S = se_heat^2, data = df, method = "reml")
cat("\n")
print(summary(m3_heat))

# ---- Model 4: AC × sex interaction ----
cat("\n", strrep("=", 70), "\n")
cat("MODEL 4: Heat ~ AC × sex + deprivation + region\n")
cat(strrep("=", 70), "\n")
m4_heat <- mixmeta(log_rr_heat ~ ac_z * female + deprivation_z + 
                     relevel(factor(macro_region), ref="Southeast"),
                   S = se_heat^2, data = df, method = "reml")
cat("\n")
print(summary(m4_heat))

# ---- Model 5: Cold ~ AC ----
cat("\n", strrep("=", 70), "\n")
cat("MODEL 5: Cold ~ AC (bivariate)\n")
cat(strrep("=", 70), "\n")
m5_cold <- mixmeta(log_rr_cold ~ ac_z, S = se_cold^2, data = df, method = "reml")
cat("\n")
print(summary(m5_cold))

# ---- Model 6: Cold ~ AC + sex + deprivation + region ----
cat("\n", strrep("=", 70), "\n")
cat("MODEL 6: Cold ~ AC + sex + deprivation + region\n")
cat(strrep("=", 70), "\n")
m6_cold <- mixmeta(log_rr_cold ~ ac_z + female + deprivation_z + 
                     relevel(factor(macro_region), ref="Southeast"),
                   S = se_cold^2, data = df, method = "reml")
cat("\n")
print(summary(m6_cold))

# ---- AIC comparison ----
cat("\n", strrep("=", 70), "\n")
cat("AIC COMPARISON\n")
cat(strrep("=", 70), "\n")
cat("\nHeat models:\n")
cat("  M1 (AC only):            AIC =", AIC(m1_heat), "\n")
cat("  M2 (AC + sex):           AIC =", AIC(m2_heat), "\n")
cat("  M3 (AC + sex + dep + reg): AIC =", AIC(m3_heat), "\n")
cat("  M4 (AC × sex + dep + reg): AIC =", AIC(m4_heat), "\n")
cat("\nCold models:\n")
cat("  M5 (AC only):            AIC =", AIC(m5_cold), "\n")
cat("  M6 (AC + sex + dep + reg): AIC =", AIC(m6_cold), "\n")

# ---- Key question: does AC add to deprivation model? ----
cat("\n", strrep("=", 70), "\n")
cat("KEY COMPARISON: Does AC add to deprivation + region model?\n")
cat(strrep("=", 70), "\n")

# Without AC
m_no_ac <- mixmeta(log_rr_heat ~ female + deprivation_z + 
                     relevel(factor(macro_region), ref="Southeast"),
                   S = se_heat^2, data = df, method = "reml")
cat("\nHeat without AC: AIC =", AIC(m_no_ac), "\n")
cat("Heat with AC:    AIC =", AIC(m3_heat), "\n")
cat("Difference:      ", AIC(m_no_ac) - AIC(m3_heat), 
    "(positive = AC improves fit)\n")

m_no_ac_cold <- mixmeta(log_rr_cold ~ female + deprivation_z + 
                          relevel(factor(macro_region), ref="Southeast"),
                        S = se_cold^2, data = df, method = "reml")
cat("\nCold without AC: AIC =", AIC(m_no_ac_cold), "\n")
cat("Cold with AC:    AIC =", AIC(m6_cold), "\n")
cat("Difference:      ", AIC(m_no_ac_cold) - AIC(m6_cold),
    "(positive = AC improves fit)\n")

# ---- Collinearity check ----
cat("\n", strrep("=", 70), "\n")
cat("COLLINEARITY CHECK\n")
cat(strrep("=", 70), "\n")
cat("VIF proxy (correlations among predictors):\n")
pred_cor <- cor(df[, c("ac_z", "deprivation_z", "gdp_z", "urban_z", "temp_sd_z")],
                use = "complete")
print(round(pred_cor, 3))

# ---- Save JSON results ----
extract_coef <- function(model, term = "ac_z") {
  s <- summary(model)$coefficients
  if (term %in% rownames(s)) {
    list(coeff = round(s[term, "Estimate"], 3),
         se    = round(s[term, "Std. Error"], 3),
         p     = round(s[term, "Pr(>|z|)"], 4))
  } else {
    list(coeff = NA, se = NA, p = NA)
  }
}

ac_results <- list(
  analysis_date = as.character(Sys.time()),
  n_obs = nrow(df),
  ac_national_mean = round(mean(df$ac_pct_2022, na.rm = TRUE), 1),
  ac_by_region = as.list(setNames(agg$ac_pct_2022, agg$macro_region)),
  correlations = list(
    ac_hdi   = round(cor(df$ac_pct_2022, df$hdi, use = "complete"), 2),
    ac_gdp   = round(cor(df$ac_pct_2022, df$gdp, use = "complete"), 2),
    ac_urban = round(cor(df$ac_pct_2022, df$urbanization_rate, use = "complete"), 2),
    ac_logrr_heat = round(cor(df$ac_pct_2022, df$log_rr_heat, use = "complete"), 2),
    ac_logrr_cold = round(cor(df$ac_pct_2022, df$log_rr_cold, use = "complete"), 2)
  ),
  heat_models = list(
    m1_bivariate    = c(extract_coef(m1_heat), aic = round(AIC(m1_heat), 2)),
    m2_sex          = c(extract_coef(m2_heat), aic = round(AIC(m2_heat), 2)),
    m3_full         = c(extract_coef(m3_heat), aic = round(AIC(m3_heat), 2)),
    m4_interaction  = list(
      ac_coeff = extract_coef(m4_heat),
      interaction = extract_coef(m4_heat, "ac_z:female"),
      aic = round(AIC(m4_heat), 2)
    )
  ),
  cold_models = list(
    m5_bivariate = c(extract_coef(m5_cold), aic = round(AIC(m5_cold), 2)),
    m6_full      = c(extract_coef(m6_cold), aic = round(AIC(m6_cold), 2))
  ),
  aic_comparison = list(
    heat_without_ac  = round(AIC(m_no_ac), 2),
    heat_with_ac     = round(AIC(m3_heat), 2),
    heat_delta       = round(AIC(m_no_ac) - AIC(m3_heat), 2),
    cold_without_ac  = round(AIC(m_no_ac_cold), 2),
    cold_with_ac     = round(AIC(m6_cold), 2),
    cold_delta       = round(AIC(m_no_ac_cold) - AIC(m6_cold), 2)
  ),
  max_p_all_models = round(max(
    extract_coef(m1_heat)$p,
    extract_coef(m2_heat)$p,
    extract_coef(m3_heat)$p,
    extract_coef(m5_cold)$p,
    extract_coef(m6_cold)$p,
    na.rm = TRUE
  ), 2)
)

out_file <- file.path("results", "ac_metareg_results.json")
write_json(ac_results, out_file, auto_unbox = TRUE, pretty = TRUE)
cat("\nResults saved to", out_file, "\n")

cat("\n\nDONE!\n")
