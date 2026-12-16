# =============================================================================
# 02a_temporal_df_sensitivity.R
# Focused sensitivity test: temporal spline df/year
# =============================================================================
# Tests how cold and heat RR estimates change with different temporal spline
# flexibility (4, 6, 7, 8, 10, 12 df/year).
#
# The baseline model uses 7 df/year. Armstrong & Bhaskaran (2014) discuss
# sensitivity to this choice for cold effect estimation.
# =============================================================================

suppressPackageStartupMessages({
  library(dlnm)
  library(mixmeta)
  library(data.table)
  library(arrow)
  library(jsonlite)
  library(splines)
})

EXPOSURE_TYPE <- "intermediate"

cat("=======================================================\n")
cat("TEMPORAL DF/YEAR SENSITIVITY:", EXPOSURE_TYPE, "\n")
cat("=======================================================\n")
cat("Started:", as.character(Sys.time()), "\n\n")

# Configuration
MAX_LAG <- 21
TEMP_DF <- 4
LAG_DF <- 4
TEMPORAL_DF_OPTIONS <- c(4, 6, 7, 8, 10, 12)

# Paths
SCRIPT_DIR <- if (length(grep("--file=", commandArgs(FALSE), value = TRUE)) > 0) {
  dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
} else getwd()

BASE_DIR <- dirname(SCRIPT_DIR)
DATA_DIR <- file.path(BASE_DIR, "phase0_data_prep", "results")
OUTPUT_DIR <- file.path(SCRIPT_DIR, "results")
dir.create(OUTPUT_DIR, showWarnings = FALSE)

# Load data
cat("[1] Loading data...\n")

# Mortality data
mort_file <- file.path(DATA_DIR, paste0("mortality_", EXPOSURE_TYPE, "_daily_elderly.parquet"))
mort <- as.data.table(read_parquet(mort_file))
cat("  Mortality:", nrow(mort), "rows\n")

# ERA5 temperature data
era5_file <- file.path(DATA_DIR, paste0("era5_", EXPOSURE_TYPE, "_daily.parquet"))
era5 <- as.data.table(read_parquet(era5_file))
cat("  ERA5:", nrow(era5), "rows\n")

# Standardize column names
region_col <- paste0(EXPOSURE_TYPE, "_code")
if (region_col %in% names(mort)) setnames(mort, region_col, "region_code")
if (region_col %in% names(era5)) setnames(era5, region_col, "region_code")

# Merge
mort[, date := as.character(as.Date(date))]
era5[, date := as.character(date)]
setkey(mort, region_code, date)
setkey(era5, region_code, date)
data <- merge(mort, era5, by = c("region_code", "date"))
data[, date := as.Date(date)]
data[, deaths := deaths_elderly]
data[, tmean := temp_mean]
setorder(data, region_code, date)
data <- data[!is.na(deaths) & !is.na(tmean)]
cat("  Merged:", nrow(data), "rows\n")

# Global knots
temp_all <- data$tmean
temp_pcts <- quantile(temp_all, probs = c(0.10, 0.75, 0.90), na.rm = TRUE)
temp_boundary <- c(0, 40)

cat("  Regions:", uniqueN(data$region_code), "\n")
cat("  GLOBAL knots:", round(temp_pcts, 1), "\n\n")

# =============================================================================
# Fit function
# =============================================================================
fit_with_temporal_df <- function(data_dt, temporal_df_per_year) {
  
  regions <- unique(data_dt$region_code)
  n_regions <- length(regions)
  
  cat(sprintf("  Fitting %d regions with %d df/year...\n", n_regions, temporal_df_per_year))
  
  mvmeta_coefs <- list()
  mvmeta_vcovs <- list()
  mvmeta_regions <- c()
  regional_rrs <- list()
  
  for (i in seq_along(regions)) {
    reg <- regions[i]
    if (i %% 50 == 0) cat(sprintf("    Progress: %d/%d\n", i, n_regions))
    
    daily <- data_dt[region_code == reg][order(date)]
    if (nrow(daily) < 365) next
    
    result <- tryCatch({
      reg_p1 <- quantile(daily$tmean, 0.01, na.rm = TRUE)
      reg_p99 <- quantile(daily$tmean, 0.99, na.rm = TRUE)
      
      cb <- crossbasis(
        daily$tmean, lag = MAX_LAG,
        argvar = list(fun = "ns", knots = temp_pcts, Boundary.knots = temp_boundary),
        arglag = list(fun = "ns", df = LAG_DF)
      )
      
      n_years <- length(unique(format(daily$date, "%Y")))
      model <- glm(
        deaths ~ cb + ns(as.numeric(date), df = temporal_df_per_year * n_years) +
          factor(format(date, "%u")),
        data = daily,
        family = quasipoisson(link = "log"),
        na.action = na.exclude
      )
      
      cb_idx <- grep("cb", names(coef(model)))
      cb_coef <- coef(model)[cb_idx]
      cb_vcov <- vcov(model)[cb_idx, cb_idx]
      
      # MMT
      mmt_min <- max(temp_boundary[1], reg_p1)
      mmt_max <- min(temp_boundary[2], reg_p99)
      temp_seq <- seq(mmt_min, mmt_max, length.out = 100)
      cp <- crosspred(cb, model, at = temp_seq, cumul = TRUE, cen = median(daily$tmean))
      mmt <- temp_seq[which.min(cp$allRRfit)]
      
      # RRs
      reg_pcts_vals <- quantile(daily$tmean, probs = c(0.01, 0.05, 0.95, 0.99), na.rm = TRUE)
      cp_pcts <- crosspred(cb, model, at = reg_pcts_vals, cumul = TRUE, cen = mmt)
      
      # SE on log-RR scale for quality filtering
      rr_p99_se <- (log(cp_pcts$allRRhigh[4]) - log(cp_pcts$allRRlow[4])) / (2 * 1.96)
      rr_p1_se <- (log(cp_pcts$allRRhigh[1]) - log(cp_pcts$allRRlow[1])) / (2 * 1.96)
      
      vcov_ok <- all(diag(cb_vcov) > 0) && all(is.finite(cb_vcov)) &&
                 is.finite(rr_p99_se) && is.finite(rr_p1_se) &&
                 rr_p99_se > 0 && rr_p1_se > 0 &&
                 rr_p99_se < 5 && rr_p1_se < 5
      
      if (vcov_ok) {
        mvmeta_coefs[[length(mvmeta_coefs) + 1]] <- as.vector(cb_coef)
        mvmeta_vcovs[[length(mvmeta_vcovs) + 1]] <- cb_vcov
        mvmeta_regions <- c(mvmeta_regions, as.character(reg))
        regional_rrs[[as.character(reg)]] <- list(
          rr_p99 = cp_pcts$allRRfit[4], rr_p95 = cp_pcts$allRRfit[3],
          rr_p5 = cp_pcts$allRRfit[2], rr_p1 = cp_pcts$allRRfit[1], mmt = mmt
        )
      }
      "success"
    }, error = function(e) "error")
  }
  
  n_success <- length(mvmeta_regions)
  cat(sprintf("    Converged: %d/%d\n", n_success, n_regions))
  if (n_success < 10) return(NULL)
  
  # Pool
  coef_matrix <- do.call(rbind, mvmeta_coefs)
  rownames(coef_matrix) <- mvmeta_regions
  for (j in seq_along(mvmeta_vcovs)) {
    v <- mvmeta_vcovs[[j]]; diag(v) <- diag(v) + 1e-6 * mean(diag(v)); mvmeta_vcovs[[j]] <- v
  }
  
  mv_fit <- tryCatch({
    mixmeta(coef_matrix, mvmeta_vcovs, method = "reml",
            control = list(maxiter = 500, showiter = TRUE))
  }, error = function(e) {
    tryCatch(mixmeta(coef_matrix, mvmeta_vcovs, method = "ml",
                     control = list(maxiter = 500)), error = function(e2) NULL)
  })
  if (is.null(mv_fit)) return(NULL)
  
  # Heterogeneity
  qinfo <- tryCatch({
    q <- qtest(mv_fit); n <- length(q$Q)
    list(Q = q$Q[n], df = q$df[n], pvalue = q$pvalue[n])
  }, error = function(e) list(Q = NA, df = NA, pvalue = NA))
  
  I2 <- if(!is.na(qinfo$Q) && !is.na(qinfo$df) && qinfo$df > 0)
    max(0, (qinfo$Q - qinfo$df) / qinfo$Q * 100) else NA
  
  # Pooled predictions
  # Median-of-regional percentiles (consistent with main analysis)
  p1 <- median(sapply(mvmeta_regions, function(reg) quantile(data_dt[region_code == reg, tmean], 0.01, na.rm = TRUE)))
  p5 <- median(sapply(mvmeta_regions, function(reg) quantile(data_dt[region_code == reg, tmean], 0.05, na.rm = TRUE)))
  p95 <- median(sapply(mvmeta_regions, function(reg) quantile(data_dt[region_code == reg, tmean], 0.95, na.rm = TRUE)))
  p99 <- median(sapply(mvmeta_regions, function(reg) quantile(data_dt[region_code == reg, tmean], 0.99, na.rm = TRUE)))
  pooled_mmt <- median(sapply(regional_rrs, function(x) x$mmt))
  
  cb_pred <- crossbasis(
    seq(temp_boundary[1], temp_boundary[2], length.out = 100),
    lag = MAX_LAG,
    argvar = list(fun = "ns", knots = temp_pcts, Boundary.knots = temp_boundary),
    arglag = list(fun = "ns", df = LAG_DF)
  )
  
  cp_pcts <- crosspred(cb_pred, coef = coef(mv_fit), vcov = vcov(mv_fit),
                        model.link = "log", at = c(p1, p5, p95, p99), cen = pooled_mmt)
  
  list(
    n_regions = n_success,
    temporal_df_per_year = temporal_df_per_year,
    pooled_mmt = pooled_mmt,
    rr_p99 = cp_pcts$allRRfit[4],
    rr_p99_ci = c(cp_pcts$allRRlow[4], cp_pcts$allRRhigh[4]),
    rr_p1 = cp_pcts$allRRfit[1],
    rr_p1_ci = c(cp_pcts$allRRlow[1], cp_pcts$allRRhigh[1]),
    rr_p95 = cp_pcts$allRRfit[3],
    rr_p95_ci = c(cp_pcts$allRRlow[3], cp_pcts$allRRhigh[3]),
    rr_p5 = cp_pcts$allRRfit[2],
    rr_p5_ci = c(cp_pcts$allRRlow[2], cp_pcts$allRRhigh[2]),
    I2 = I2
  )
}

# =============================================================================
# Run all temporal df specifications
# =============================================================================
cat("\n[2] Running temporal df sensitivity...\n")

results <- list()
for (tdf in TEMPORAL_DF_OPTIONS) {
  cat(sprintf("\n━━━ %d df/year ━━━\n", tdf))
  r <- fit_with_temporal_df(data, tdf)
  if (!is.null(r)) {
    results[[paste0("df_", tdf)]] <- r
    cat(sprintf("    Heat P99: RR %.3f (%.3f–%.3f)\n", r$rr_p99, r$rr_p99_ci[1], r$rr_p99_ci[2]))
    cat(sprintf("    Cold P1:  RR %.3f (%.3f–%.3f)\n", r$rr_p1, r$rr_p1_ci[1], r$rr_p1_ci[2]))
    cat(sprintf("    I²: %.1f%%\n", r$I2))
  } else {
    cat("    FAILED\n")
  }
}

# =============================================================================
# Summary
# =============================================================================
cat("\n=======================================================\n")
cat("TEMPORAL DF/YEAR SENSITIVITY SUMMARY\n")
cat("=======================================================\n")
cat(sprintf("%-8s %18s %18s %8s\n", "df/year", "Heat RR (P99)", "Cold RR (P1)", "I² (%)"))
cat(strrep("-", 55), "\n")

for (name in names(results)) {
  r <- results[[name]]
  marker <- if (r$temporal_df_per_year == 7) " ← baseline" else ""
  cat(sprintf("%-8d %6.3f (%.3f–%.3f) %6.3f (%.3f–%.3f) %6.1f%s\n",
              r$temporal_df_per_year,
              r$rr_p99, r$rr_p99_ci[1], r$rr_p99_ci[2],
              r$rr_p1, r$rr_p1_ci[1], r$rr_p1_ci[2],
              r$I2, marker))
}

# Save
output_file <- file.path(OUTPUT_DIR, "temporal_df_sensitivity.json")
write_json(results, output_file, auto_unbox = TRUE, pretty = TRUE, digits = 6)
cat("\nSaved to:", output_file, "\n")
cat("Done!", as.character(Sys.time()), "\n")
