# =============================================================================
# 04f_stratification.R
# Subgroup Stratification: Macro-Region, GDP Tertile, Urbanisation Tertile
# =============================================================================
#
# Purpose:
#   Produces Table 7 in the manuscript: pooled heat (P99) and cold (P1) RRs
#   for strata defined by macro-region, GDP per capita tertile, and
#   urbanisation rate tertile.
#
# Approach:
#   1. Fit per-region DLNMs (identical to 04a_meta_regression.R)
#   2. Merge macro-region from regional_covariates.csv,
#      GDP and urbanisation from ses_{EXPOSURE_TYPE}_covariates.csv
#   3. For each subgroup, run separate mixmeta pooling of the DLNM
#      cross-basis coefficients and evaluate the pooled curve at P1 and P99
#   4. Output stratification_r_{EXPOSURE_TYPE}.json
#
# References:
#   - Gasparrini et al. (2015) Lancet
#   - Tobias et al. (2017) EHP
#
# =============================================================================

suppressPackageStartupMessages({
  library(dlnm)
  library(mixmeta)
  library(data.table)
  library(arrow)
  library(jsonlite)
  library(splines)
})

# Get exposure type from command line args
args <- commandArgs(trailingOnly = TRUE)
EXPOSURE_TYPE <- if (length(args) > 0) args[1] else "intermediate"

cat("=======================================================\n")
cat("SUBGROUP STRATIFICATION:", EXPOSURE_TYPE, "\n")
cat("=======================================================\n")
cat("Started:", as.character(Sys.time()), "\n\n")

# Configuration (must match main analysis)
MAX_LAG  <- 21
TEMP_DF  <- 4
LAG_DF   <- 4

# -----------------------------------------------------------------------------
# 1. Load Data
# -----------------------------------------------------------------------------
SCRIPT_DIR <- tryCatch({
  dirname(normalizePath(sys.frame(1)$ofile))
}, error = function(e) {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("--file=", args, value = TRUE)
  if (length(file_arg) > 0) {
    dirname(normalizePath(sub("--file=", "", file_arg)))
  } else {
    getwd()
  }
})

DATA_DIR   <- file.path(SCRIPT_DIR, "..", "phase0_data_prep", "results")
OUTPUT_DIR <- file.path(SCRIPT_DIR, "results")
dir.create(OUTPUT_DIR, showWarnings = FALSE)

cat("[1] Loading data...\n")

# Mortality data  (elderly)
mort_file <- file.path(DATA_DIR, paste0("mortality_", EXPOSURE_TYPE, "_daily_elderly.parquet"))
mort <- as.data.table(read_parquet(mort_file))

# ERA5 temperature data
era5_file <- file.path(DATA_DIR, paste0("era5_", EXPOSURE_TYPE, "_daily.parquet"))
era5 <- as.data.table(read_parquet(era5_file))

# Regional covariates (macro_region, mean_temp_annual)
reg_cov <- fread(file.path(DATA_DIR, "regional_covariates.csv"))
cat("  Regional covariates columns:", paste(names(reg_cov), collapse = ", "), "\n")

# SES covariates (gdp_per_capita, urbanization_rate)
ses_file <- file.path(DATA_DIR, paste0("ses_", EXPOSURE_TYPE, "_covariates.csv"))
ses_cov <- fread(ses_file)
cat("  SES covariates columns:", paste(names(ses_cov), collapse = ", "), "\n")

# Standardise column names ------------------------------------------------
region_col <- paste0(EXPOSURE_TYPE, "_code")
if (region_col %in% names(mort))     setnames(mort,    region_col, "region_code")
if (region_col %in% names(era5))     setnames(era5,    region_col, "region_code")
if (region_col %in% names(ses_cov))  setnames(ses_cov, region_col, "region_code")

# Convert dates
mort[, date := as.character(as.Date(date))]
era5[, date := as.character(date)]

# Merge mortality + temperature
setkey(mort, region_code, date)
setkey(era5, region_code, date)
data <- merge(mort, era5, by = c("region_code", "date"))
data[, date := as.Date(date)]

# Working columns
data[, deaths := deaths_elderly]
data[, tmean  := temp_mean]
data <- data[!is.na(deaths) & !is.na(tmean)]
setorder(data, region_code, date)

# Global knots (must match main analysis exactly)
temp_pcts     <- quantile(data$tmean, probs = c(0.10, 0.75, 0.90), na.rm = TRUE)
temp_boundary <- c(0, 40)

# Evaluation percentiles
temp_p01 <- quantile(data$tmean, 0.01, na.rm = TRUE)
temp_p99 <- quantile(data$tmean, 0.99, na.rm = TRUE)

regions  <- unique(data$region_code)
n_regions <- length(regions)

cat("  Regions:", n_regions, "\n")
cat("  GLOBAL knots (P10/P75/P90):", round(temp_pcts, 1), "\n")
cat("  Boundary knots:", temp_boundary, "\n")
cat("  Evaluation temps: P1 =", round(temp_p01, 1), " P99 =", round(temp_p99, 1), "\n\n")

# -----------------------------------------------------------------------------
# 2. Fit Region-Specific DLNMs
# -----------------------------------------------------------------------------
cat("[2] Fitting region-specific DLNMs...\n")

mvmeta_coefs  <- list()
mvmeta_vcovs  <- list()
mvmeta_regions <- c()
region_mmts   <- list()

for (i in seq_along(regions)) {
  reg <- regions[i]
  if (i %% 50 == 0) cat(sprintf("  Progress: %d/%d\n", i, n_regions))

  daily <- data[region_code == reg][order(date)]
  if (nrow(daily) < 365) next

  result <- tryCatch({
    reg_p1  <- quantile(daily$tmean, 0.01, na.rm = TRUE)
    reg_p99 <- quantile(daily$tmean, 0.99, na.rm = TRUE)

    cb <- crossbasis(
      daily$tmean,
      lag = MAX_LAG,
      argvar = list(fun = "ns", knots = temp_pcts, Boundary.knots = temp_boundary),
      arglag = list(fun = "ns", df = LAG_DF)
    )

    model <- glm(
      deaths ~ cb + ns(as.numeric(date), df = 7 * length(unique(format(daily$date, "%Y")))) +
        factor(format(date, "%u")),
      data = daily,
      family = quasipoisson(link = "log"),
      na.action = na.exclude
    )

    cb_idx  <- grep("cb", names(coef(model)))
    cb_coef <- coef(model)[cb_idx]
    cb_vcov <- vcov(model)[cb_idx, cb_idx]

    # Find MMT
    mmt_min <- max(temp_boundary[1], reg_p1)
    mmt_max <- min(temp_boundary[2], reg_p99)
    temp_seq <- seq(mmt_min, mmt_max, length.out = 100)
    cp <- crosspred(cb, model, at = temp_seq, cumul = TRUE, cen = median(daily$tmean))
    mmt <- temp_seq[which.min(cp$allRRfit)]

    vcov_ok <- all(diag(cb_vcov) > 0) && all(is.finite(cb_vcov))

    if (vcov_ok) {
      idx <- length(mvmeta_coefs) + 1
      mvmeta_coefs[[idx]]  <- as.vector(cb_coef)
      mvmeta_vcovs[[idx]]  <- cb_vcov
      mvmeta_regions       <- c(mvmeta_regions, as.character(reg))
      region_mmts[[as.character(reg)]] <- mmt
    }

    "success"
  }, error = function(e) "error")
}

n_success <- length(mvmeta_regions)
cat(sprintf("  Successful fits: %d/%d (%.1f%%)\n", n_success, n_regions, 100 * n_success / n_regions))

if (n_success < 10) stop("Too few regions for stratification")

# Prepare coef / vcov matrices
coef_mat <- do.call(rbind, mvmeta_coefs)
rownames(coef_mat) <- mvmeta_regions

# Regularize vcov matrices (add small ridge — matches main analysis)
for (j in seq_along(mvmeta_vcovs)) {
  v <- mvmeta_vcovs[[j]]
  diag(v) <- diag(v) + 1e-6 * mean(diag(v))
  mvmeta_vcovs[[j]] <- v
}

# Build mapping table (region → covariates)
reg_dt <- data.table(region_code = as.integer(mvmeta_regions))

# Merge macro_region + mean_temp_annual from regional_covariates
# regional_covariates.csv uses intermediate-level codes.  When running at the
# immediate level we bridge via municipality_to_all_regions_map.csv.
if (EXPOSURE_TYPE == "immediate") {
  map_file <- file.path(DATA_DIR, "municipality_to_all_regions_map.csv")
  region_map <- fread(map_file)
  imm_to_int <- unique(region_map[, .(immediate_code, intermediate_code)])
  reg_dt[, immediate_code := region_code]
  reg_dt <- merge(reg_dt, imm_to_int, by = "immediate_code", all.x = TRUE)
  reg_dt <- merge(reg_dt, reg_cov[, .(region_code, macro_region, mean_temp_annual)],
                  by.x = "intermediate_code", by.y = "region_code", all.x = TRUE)
  reg_dt[, c("immediate_code", "intermediate_code") := NULL]
  cat(sprintf("  Bridged %d immediate regions to intermediate covariates\n", nrow(reg_dt)))
} else {
  reg_dt <- merge(reg_dt, reg_cov[, .(region_code, macro_region, mean_temp_annual)],
                  by = "region_code", all.x = TRUE)
}

# Merge gdp_per_capita + urbanization_rate from SES covariates
reg_dt <- merge(reg_dt, ses_cov[, .(region_code, gdp_per_capita, urbanization_rate)],
                by = "region_code", all.x = TRUE)

cat("  Merged covariates for", nrow(reg_dt), "regions\n")
cat("  Missing macro_region:", sum(is.na(reg_dt$macro_region)), "\n")
cat("  Missing GDP:", sum(is.na(reg_dt$gdp_per_capita)), "\n")
cat("  Missing urbanisation:", sum(is.na(reg_dt$urbanization_rate)), "\n\n")

# Compute GDP and urbanisation tertiles
reg_dt[!is.na(gdp_per_capita), gdp_tertile := cut(
  gdp_per_capita,
  breaks = quantile(gdp_per_capita, probs = c(0, 1/3, 2/3, 1), na.rm = TRUE),
  labels = c("Low", "Medium", "High"),
  include.lowest = TRUE
)]

reg_dt[!is.na(urbanization_rate), urban_tertile := cut(
  urbanization_rate,
  breaks = quantile(urbanization_rate, probs = c(0, 1/3, 2/3, 1), na.rm = TRUE),
  labels = c("Low", "Medium", "High"),
  include.lowest = TRUE
)]

cat("  GDP tertile distribution:\n")
print(reg_dt[, .N, by = gdp_tertile][order(gdp_tertile)])
cat("  Urbanisation tertile distribution:\n")
print(reg_dt[, .N, by = urban_tertile][order(urban_tertile)])

# Mean temperature by region (from the daily data)
mean_temps <- data[, .(mean_temp = mean(tmean, na.rm = TRUE)), by = region_code]
mean_temps[, region_code := as.integer(as.character(region_code))]
reg_dt <- merge(reg_dt, mean_temps, by = "region_code", all.x = TRUE)

# -----------------------------------------------------------------------------
# 3. Pooling function: mixmeta per subgroup
# -----------------------------------------------------------------------------

pool_subgroup <- function(region_indices, label, sub_data = NULL) {
  # region_indices: integer positions in coef_mat / mvmeta_vcovs
  # sub_data: data.table of daily data for these regions (for subgroup-specific percentiles)
  cat(sprintf("\n  Pooling subgroup '%s' (%d regions)...\n", label, length(region_indices)))

  if (length(region_indices) < 3) {
    cat("    Too few regions, skipping\n")
    return(list(n_regions = length(region_indices),
                heat = list(rr = NA, ci_low = NA, ci_high = NA),
                cold = list(rr = NA, ci_low = NA, ci_high = NA),
                mean_temp = NA))
  }

  sub_coef <- coef_mat[region_indices, , drop = FALSE]
  sub_vcov <- mvmeta_vcovs[region_indices]

  # Fit random-effects meta-analysis
  mv <- tryCatch(
    mixmeta(sub_coef, S = sub_vcov, method = "reml",
            control = list(maxiter = 300)),
    error = function(e) {
      cat("    REML failed, trying ML...\n")
      tryCatch(
        mixmeta(sub_coef, S = sub_vcov, method = "ml",
                control = list(maxiter = 300)),
        error = function(e2) {
          cat("    ML also failed:", e2$message, "\n")
          NULL
        }
      )
    }
  )

  if (is.null(mv)) {
    return(list(n_regions = length(region_indices),
                heat = list(rr = NA, ci_low = NA, ci_high = NA),
                cold = list(rr = NA, ci_low = NA, ci_high = NA),
                mean_temp = NA))
  }

  # Predict from pooled model — create a "prediction" crossbasis
  # We need to build a basis using the pooled coefficients
  # The pooled coef vector has the same structure as any region's cb coef
  n_coef <- ncol(sub_coef)

  # Build a "virtual" cross-basis for prediction
  # Generate a long enough temperature vector for basis creation
  temp_pred <- seq(temp_boundary[1], temp_boundary[2], length.out = 200)
  cb_pred <- crossbasis(
    temp_pred,
    lag = MAX_LAG,
    argvar = list(fun = "ns", knots = temp_pcts, Boundary.knots = temp_boundary),
    arglag = list(fun = "ns", df = LAG_DF)
  )

  # Find pooled MMT
  cp_mmt <- crosspred(cb_pred, coef = coef(mv), vcov = vcov(mv),
                       model.link = "log", at = temp_pred, cumul = TRUE,
                       cen = median(temp_pred))
  mmt <- temp_pred[which.min(cp_mmt$allRRfit)]

  # Use subgroup-specific P1/P99 if data provided, otherwise global
  if (!is.null(sub_data) && nrow(sub_data) > 0) {
    sub_p01 <- quantile(sub_data$tmean, 0.01, na.rm = TRUE)
    sub_p99 <- quantile(sub_data$tmean, 0.99, na.rm = TRUE)
    cat(sprintf("    Subgroup P1=%.1f, P99=%.1f\n", sub_p01, sub_p99))
  } else {
    sub_p01 <- temp_p01
    sub_p99 <- temp_p99
  }

  # Predict at subgroup P1 and P99
  eval_temps <- c(sub_p01, sub_p99)
  cp <- crosspred(cb_pred, coef = coef(mv), vcov = vcov(mv),
                   model.link = "log", at = eval_temps, cumul = TRUE,
                   cen = mmt)

  rr_cold <- cp$allRRfit[1]
  cold_ci <- c(cp$allRRlow[1], cp$allRRhigh[1])
  rr_heat <- cp$allRRfit[2]
  heat_ci <- c(cp$allRRlow[2], cp$allRRhigh[2])

  # Mean temperature for subgroup regions
  sub_regions <- as.integer(mvmeta_regions[region_indices])
  sub_mean_temp <- mean(reg_dt[region_code %in% sub_regions, mean_temp], na.rm = TRUE)

  cat(sprintf("    Heat RR: %.3f (%.3f-%.3f)\n", rr_heat, heat_ci[1], heat_ci[2]))
  cat(sprintf("    Cold RR: %.3f (%.3f-%.3f)\n", rr_cold, cold_ci[1], cold_ci[2]))
  cat(sprintf("    MMT: %.1f°C, Mean temp: %.1f°C\n", mmt, sub_mean_temp))

  list(
    n_regions = length(region_indices),
    heat = list(rr = rr_heat, ci_low = heat_ci[1], ci_high = heat_ci[2]),
    cold = list(rr = rr_cold, ci_low = cold_ci[1], ci_high = cold_ci[2]),
    mmt = mmt,
    mean_temp = round(sub_mean_temp, 1)
  )
}

# -----------------------------------------------------------------------------
# 4. Run Stratified Pooling
# -----------------------------------------------------------------------------
cat("\n[3] Running stratified pooling...\n")

results <- list()

# Helper to get data subset for a group of region indices
get_sub_data <- function(region_indices) {
  sub_regions <- as.integer(mvmeta_regions[region_indices])
  data[region_code %in% sub_regions]
}

# --- 4a. By Macro-Region ---
cat("\n=== MACRO-REGION STRATIFICATION ===\n")
macro_order <- c("South", "Southeast", "Central-West", "North", "Northeast")
results$macro_region <- list()

for (mr in macro_order) {
  idx <- which(reg_dt$macro_region == mr)
  if (length(idx) > 0) {
    results$macro_region[[mr]] <- pool_subgroup(idx, mr, get_sub_data(idx))
  }
}

# --- 4b. By GDP Tertile ---
cat("\n=== GDP TERTILE STRATIFICATION ===\n")
results$gdp_tertile <- list()

for (tert in c("Low", "Medium", "High")) {
  idx <- which(reg_dt$gdp_tertile == tert)
  if (length(idx) > 0) {
    results$gdp_tertile[[tert]] <- pool_subgroup(idx, paste("GDP", tert), get_sub_data(idx))
  }
}

# --- 4c. By Urbanisation Tertile ---
cat("\n=== URBANISATION TERTILE STRATIFICATION ===\n")
results$urban_tertile <- list()

for (tert in c("Low", "Medium", "High")) {
  idx <- which(reg_dt$urban_tertile == tert)
  if (length(idx) > 0) {
    results$urban_tertile[[tert]] <- pool_subgroup(idx, paste("Urban", tert), get_sub_data(idx))
  }
}

# -----------------------------------------------------------------------------
# 5. Summary
# -----------------------------------------------------------------------------
cat("\n=======================================================\n")
cat("STRATIFICATION SUMMARY\n")
cat("=======================================================\n")

cat("\n--- By Macro-Region ---\n")
cat(sprintf("%-15s %5s %20s %20s %8s\n", "Region", "N", "Heat RR (P99)", "Cold RR (P1)", "Mean °C"))
cat(strrep("-", 70), "\n")
for (mr in macro_order) {
  r <- results$macro_region[[mr]]
  if (!is.null(r)) {
    cat(sprintf("%-15s %5d %6.2f (%.2f-%.2f) %6.2f (%.2f-%.2f) %8.1f\n",
                mr, r$n_regions,
                r$heat$rr, r$heat$ci_low, r$heat$ci_high,
                r$cold$rr, r$cold$ci_low, r$cold$ci_high,
                r$mean_temp))
  }
}

cat("\n--- By GDP Tertile ---\n")
for (tert in c("Low", "Medium", "High")) {
  r <- results$gdp_tertile[[tert]]
  if (!is.null(r)) {
    cat(sprintf("%-15s %5d %6.2f (%.2f-%.2f) %6.2f (%.2f-%.2f)\n",
                tert, r$n_regions,
                r$heat$rr, r$heat$ci_low, r$heat$ci_high,
                r$cold$rr, r$cold$ci_low, r$cold$ci_high))
  }
}

cat("\n--- By Urbanisation Tertile ---\n")
for (tert in c("Low", "Medium", "High")) {
  r <- results$urban_tertile[[tert]]
  if (!is.null(r)) {
    cat(sprintf("%-15s %5d %6.2f (%.2f-%.2f) %6.2f (%.2f-%.2f)\n",
                tert, r$n_regions,
                r$heat$rr, r$heat$ci_low, r$heat$ci_high,
                r$cold$rr, r$cold$ci_low, r$cold$ci_high))
  }
}

# -----------------------------------------------------------------------------
# 6. Save Results
# -----------------------------------------------------------------------------
cat("\n[6] Saving results...\n")

output <- list(
  exposure_type = EXPOSURE_TYPE,
  analysis_date = as.character(Sys.time()),
  n_regions_total = n_success,
  eval_temperatures = list(
    cold_p1 = as.numeric(temp_p01),
    heat_p99 = as.numeric(temp_p99)
  ),
  macro_region = results$macro_region,
  gdp_tertile = results$gdp_tertile,
  urban_tertile = results$urban_tertile
)

output_file <- file.path(OUTPUT_DIR, paste0("stratification_r_", EXPOSURE_TYPE, ".json"))
write_json(output, output_file, auto_unbox = TRUE, pretty = TRUE, digits = 6)
cat("  JSON saved to:", output_file, "\n")

cat("\n=======================================================\n")
cat("Done!", as.character(Sys.time()), "\n")
cat("=======================================================\n")
