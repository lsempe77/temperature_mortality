# =============================================================================
# 01b_burden_pandemic_excluded.R
# Compute attributable burden excluding pandemic years (2020-2021)
# Uses the SAME pooled RR curves from the main analysis, just applied to
# the pandemic-excluded mortality subset (2010-2019 + 2022-2024)
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(arrow)
  library(dlnm)
  library(splines)
  library(jsonlite)
})

cat("=======================================================\n")
cat("PANDEMIC-EXCLUDED BURDEN CALCULATION\n")
cat("=======================================================\n")

# --- Args & Paths ---
args <- commandArgs(trailingOnly = TRUE)
EXPOSURE_TYPE <- if (length(args) > 0) args[1] else "intermediate"
cat("Exposure type:", EXPOSURE_TYPE, "\n")

get_script_dir <- function() {
  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", cmd_args, value = TRUE)
  if (length(file_arg) > 0) return(dirname(normalizePath(sub("^--file=", "", file_arg))))
  return(".")
}
SCRIPT_DIR <- get_script_dir()
DATA_DIR   <- normalizePath(file.path(SCRIPT_DIR, "../phase0_data_prep/results"), mustWork = FALSE)
DLNM_DIR   <- file.path(SCRIPT_DIR, "results")
OUTPUT_DIR <- file.path(SCRIPT_DIR, "results")
dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)

# --- Load DLNM Results ---
cat("\n[1] Loading DLNM results...\n")
dlnm_file <- file.path(DLNM_DIR, paste0("dlnm_r_", EXPOSURE_TYPE, "_results_v2.json"))
if (!file.exists(dlnm_file)) stop("DLNM results not found: ", dlnm_file)
dlnm_results <- fromJSON(dlnm_file)

TEMP_BOUNDARY <- dlnm_results$dlnm_params$temp_boundary
TEMP_KNOTS    <- dlnm_results$dlnm_params$temp_knots
MAX_LAG       <- dlnm_results$dlnm_params$max_lag
LAG_DF        <- dlnm_results$dlnm_params$lag_df

pooled_coef <- dlnm_results$pooled$pooled_coef
n_params    <- dlnm_results$pooled$n_params
pooled_vcov <- matrix(dlnm_results$pooled$pooled_vcov, nrow = n_params, ncol = n_params)
pooled_mmt  <- dlnm_results$pooled$mmt

cat("  Pooled MMT:", round(pooled_mmt, 2), "°C\n")

# --- Load Daily Data ---
cat("\n[2] Loading daily data...\n")
mort_file <- file.path(DATA_DIR, paste0("mortality_", EXPOSURE_TYPE, "_daily_elderly.parquet"))
era5_file <- file.path(DATA_DIR, paste0("era5_", EXPOSURE_TYPE, "_daily.parquet"))
mort <- as.data.table(read_parquet(mort_file))
era5 <- as.data.table(read_parquet(era5_file))

region_col <- paste0(EXPOSURE_TYPE, "_code")
if (region_col %in% names(mort)) setnames(mort, region_col, "region_code")
mort[, date := as.character(as.Date(date))]
era5[, date := as.character(date)]
setkey(mort, region_code, date)
setkey(era5, region_code, date)
data <- merge(mort, era5, by = c("region_code", "date"))
data[, date := as.Date(date)]
data[, deaths := deaths_elderly]
data[, tmean := temp_mean]
data <- data[!is.na(deaths) & !is.na(tmean)]
data[, year := year(date)]

cat("  Total rows:", format(nrow(data), big.mark = ","), "\n")

# --- Filter to pandemic-excluded years ---
EXCLUDE_YEARS <- c(2020L, 2021L)
data_full <- copy(data)
data_excl <- data[!year %in% EXCLUDE_YEARS]

cat("\n[3] Filtering to pandemic-excluded years...\n")
cat("  Excluded years:", paste(EXCLUDE_YEARS, collapse = ", "), "\n")
cat("  Full dataset:", format(nrow(data_full), big.mark = ","), "rows\n")
cat("  Excluded subset:", format(nrow(data_excl), big.mark = ","), "rows\n")
cat("  Years remaining:", paste(sort(unique(data_excl$year)), collapse = ", "), "\n")

# --- Build RR lookup ---
cat("\n[4] Building RR lookup from pooled curves...\n")
temp_for_pred <- seq(min(data_excl$tmean, na.rm = TRUE), max(data_excl$tmean, na.rm = TRUE), by = 0.1)
cb_pred <- crossbasis(
  temp_for_pred, lag = MAX_LAG,
  argvar = list(fun = "ns", knots = TEMP_KNOTS, Boundary.knots = TEMP_BOUNDARY),
  arglag = list(fun = "ns", df = LAG_DF)
)
cp_pooled <- crosspred(
  cb_pred, coef = pooled_coef, vcov = pooled_vcov,
  model.link = "log", at = temp_for_pred, cen = pooled_mmt
)
rr_func <- approxfun(temp_for_pred, cp_pooled$allRRfit, rule = 2)

# --- Compute burden on excluded subset ---
cat("\n[5] Computing attributable burden on pandemic-excluded subset...\n")
data_excl[, rr := rr_func(tmean)]
data_excl[, af := fifelse(rr > 1, (rr - 1) / rr, 0)]
data_excl[, an := af * deaths]
data_excl[, is_heat := tmean > pooled_mmt]
data_excl[, is_cold := tmean < pooled_mmt]

# National totals
total_deaths_excl <- sum(data_excl$deaths)
total_an_excl     <- sum(data_excl$an, na.rm = TRUE)
heat_an_excl      <- sum(data_excl$an[data_excl$is_heat], na.rm = TRUE)
cold_an_excl      <- sum(data_excl$an[data_excl$is_cold], na.rm = TRUE)
n_region_days     <- nrow(data_excl)
n_regions         <- uniqueN(data_excl$region_code)
n_years_excl      <- n_region_days / n_regions / 365.25

cat("  Total deaths (excl. pandemic):", format(total_deaths_excl, big.mark = ","), "\n")
cat("  Total attributable (excl.):", format(round(total_an_excl), big.mark = ","), "\n")
cat("  Heat attributable:", format(round(heat_an_excl), big.mark = ","), "\n")
cat("  Cold attributable:", format(round(cold_an_excl), big.mark = ","), "\n")
cat("  Total AF:", round(total_an_excl / total_deaths_excl * 100, 2), "%\n")
cat("  Effective data-years:", round(n_years_excl, 1), "\n")

# Also compute on full dataset for comparison
data_full[, rr := rr_func(tmean)]
data_full[, af := fifelse(rr > 1, (rr - 1) / rr, 0)]
data_full[, an := af * deaths]
total_an_full <- sum(data_full$an, na.rm = TRUE)

# Annual burden by year (for pandemic-excluded)
annual_excl <- data_excl[, .(
  total_deaths = sum(deaths),
  heat_an = sum(an[is_heat == TRUE], na.rm = TRUE),
  cold_an = sum(an[is_cold == TRUE], na.rm = TRUE),
  total_an = sum(an, na.rm = TRUE)
), by = year]
annual_excl[, total_af := total_an / total_deaths * 100]

cat("\n  Annual breakdown:\n")
print(annual_excl[order(year)])

# --- Save results ---
cat("\n[6] Saving results...\n")
output <- list(
  exposure_type = EXPOSURE_TYPE,
  analysis_date = as.character(Sys.time()),
  excluded_years = EXCLUDE_YEARS,
  full_dataset = list(
    total_deaths = sum(data_full$deaths),
    total_attributable = round(total_an_full),
    n_region_days = nrow(data_full)
  ),
  pandemic_excluded = list(
    total_deaths = total_deaths_excl,
    total_attributable = round(total_an_excl),
    heat_attributable = round(heat_an_excl),
    cold_attributable = round(cold_an_excl),
    total_af_pct = round(total_an_excl / total_deaths_excl * 100, 2),
    heat_af_pct = round(heat_an_excl / total_deaths_excl * 100, 2),
    cold_af_pct = round(cold_an_excl / total_deaths_excl * 100, 2),
    n_region_days = n_region_days,
    n_regions = n_regions,
    n_years = round(n_years_excl, 1),
    annual_attributable = round(total_an_excl / n_years_excl)
  ),
  annual_burden = as.data.frame(annual_excl)
)

output_file <- file.path(OUTPUT_DIR, paste0("burden_pandemic_excluded_", EXPOSURE_TYPE, ".json"))
write_json(output, output_file, auto_unbox = TRUE, pretty = TRUE, digits = 6)
cat("  Saved:", output_file, "\n")

cat("\n=======================================================\n")
cat("Summary: Pandemic-excluded 15-year attributable burden =",
    format(round(total_an_excl), big.mark = ","), "\n")
cat("  vs full dataset =", format(round(total_an_full), big.mark = ","), "\n")
cat("  Difference:", round((total_an_excl / total_an_full - 1) * 100, 1), "%\n")
cat("=======================================================\n")
cat("Done.\n")
