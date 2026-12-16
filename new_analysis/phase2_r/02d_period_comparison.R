# =============================================================================
# Period Comparison: Pre-pandemic vs Post-pandemic DLNM
# Fits the full DLNM pipeline separately on 2010-2019 and 2022-2024
# to test temporal stability of temperature-mortality associations
# =============================================================================

suppressPackageStartupMessages({
  library(dlnm)
  library(mixmeta)
  library(data.table)
  library(arrow)
  library(jsonlite)
  library(splines)
})

cat("=======================================================\n")
cat("Period Comparison Analysis\n")
cat("=======================================================\n")

# --- Paths ---
get_script_dir <- function() {
  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", cmd_args, value = TRUE)
  if (length(file_arg) > 0) return(dirname(normalizePath(sub("^--file=", "", file_arg))))
  return(".")
}
script_dir <- get_script_dir()
DATA_DIR   <- normalizePath(file.path(script_dir, "../phase0_data_prep/results"), mustWork = FALSE)
OUTPUT_DIR <- normalizePath(file.path(script_dir, "results"), mustWork = FALSE)
dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)

# --- DLNM parameters (must match main analysis exactly) ---
EXPOSURE_TYPE <- "intermediate"
MAX_LAG <- 21
LAG_DF  <- 4

# --- Load data ---
cat("\nLoading data...\n")
mort <- as.data.table(read_parquet(file.path(DATA_DIR, paste0("mortality_", EXPOSURE_TYPE, "_daily_elderly.parquet"))))
era5 <- as.data.table(read_parquet(file.path(DATA_DIR, paste0("era5_", EXPOSURE_TYPE, "_daily.parquet"))))

region_col <- paste0(EXPOSURE_TYPE, "_code")
if (region_col %in% names(mort)) setnames(mort, region_col, "region_code")

mort[, date := as.Date(date)]
era5[, date := as.Date(date)]
setkey(mort, region_code, date)
setkey(era5, region_code, date)
data <- merge(mort, era5, by = c("region_code", "date"))
data[, deaths := deaths_elderly]
data[, tmean := temp_mean]
setorder(data, region_code, date)
data <- data[!is.na(deaths) & !is.na(tmean)]

# --- Global temperature knots (from ALL data, same as main analysis) ---
temp_all <- data$tmean
temp_pcts <- quantile(temp_all, probs = c(0.10, 0.75, 0.90), na.rm = TRUE)
temp_boundary <- c(0, 40)
cat("Global knots:", paste(round(temp_pcts, 1), collapse = ", "), "\n")

# --- Define periods ---
periods <- list(
  pre_pandemic  = list(label = "2010-2019", years = 2010:2019),
  post_pandemic = list(label = "2022-2024", years = 2022:2024)
)

data[, year := as.integer(format(date, "%Y"))]

# --- Function to fit DLNM + pool for a subset of years ---
fit_period <- function(dt_sub, period_label) {
  cat("\n--- Fitting", period_label, "---\n")
  
  regions <- unique(dt_sub$region_code)
  n_regions <- length(regions)
  cat("  Regions:", n_regions, " | Rows:", nrow(dt_sub), "\n")
  
  coefs_list <- list()
  vcovs_list <- list()
  valid_regions <- c()
  region_pcts_list <- list()
  
  for (i in seq_along(regions)) {
    rc <- regions[i]
    rd <- dt_sub[region_code == rc]
    
    if (nrow(rd) < 365) next
    
    result <- tryCatch({
      n_years <- as.numeric(difftime(max(rd$date), min(rd$date), units = "days")) / 365.25
      n_years <- max(n_years, 1)
      
      # Cross-basis (same spec as main)
      cb <- crossbasis(
        rd$tmean, lag = MAX_LAG,
        argvar = list(fun = "ns", knots = temp_pcts, Boundary.knots = temp_boundary),
        arglag = list(fun = "ns", df = LAG_DF)
      )
      
      # GLM
      model <- glm(deaths ~ cb + ns(as.numeric(date), df = round(7 * n_years)) + factor(format(date, "%u")),
                    family = quasipoisson(link = "log"), data = rd)
      
      # Extract coef/vcov
      cb_idx <- grep("^cb", names(coef(model)))
      cb_coef <- coef(model)[cb_idx]
      cb_vcov <- vcov(model)[cb_idx, cb_idx]
      
      # Region percentiles
      rpcts <- quantile(rd$tmean, c(0.01, 0.05, 0.50, 0.95, 0.99), na.rm = TRUE)
      
      if (all(is.finite(diag(cb_vcov))) && all(diag(cb_vcov) > 0)) {
        list(coef = cb_coef, vcov = cb_vcov, pcts = rpcts)
      } else NULL
    }, error = function(e) NULL)
    
    if (!is.null(result)) {
      coefs_list[[length(coefs_list) + 1]] <- result$coef
      vcovs_list[[length(vcovs_list) + 1]] <- result$vcov
      valid_regions <- c(valid_regions, rc)
      region_pcts_list[[length(region_pcts_list) + 1]] <- result$pcts
    }
  }
  
  n_valid <- length(valid_regions)
  cat("  Valid for meta-analysis:", n_valid, "\n")
  
  if (n_valid < 10) {
    cat("  ERROR: Too few regions for meta-analysis\n")
    return(NULL)
  }
  
  # --- Pool via mixmeta ---
  coef_matrix <- do.call(rbind, coefs_list)
  rownames(coef_matrix) <- valid_regions
  
  # Regularize vcov
  for (j in seq_along(vcovs_list)) {
    v <- vcovs_list[[j]]
    diag(v) <- diag(v) + 1e-6 * mean(diag(v))
    vcovs_list[[j]] <- v
  }
  
  mv_fit <- tryCatch(
    mixmeta(coef_matrix, vcovs_list, method = "reml",
            control = list(maxiter = 500)),
    error = function(e) {
      tryCatch(
        mixmeta(coef_matrix, vcovs_list, method = "ml",
                control = list(maxiter = 500)),
        error = function(e2) NULL
      )
    }
  )
  
  if (is.null(mv_fit)) {
    cat("  ERROR: Meta-analysis failed\n")
    return(NULL)
  }
  
  pooled_coef <- coef(mv_fit)
  pooled_vcov <- vcov(mv_fit)
  
  # Find pooled MMT
  temp_seq <- seq(temp_boundary[1], temp_boundary[2], length.out = 200)
  cb_pred <- crossbasis(temp_seq, lag = MAX_LAG,
                        argvar = list(fun = "ns", knots = temp_pcts, Boundary.knots = temp_boundary),
                        arglag = list(fun = "ns", df = LAG_DF))
  
  init_cen <- median(temp_all, na.rm = TRUE)
  cp_init <- crosspred(cb_pred, coef = pooled_coef, vcov = pooled_vcov,
                       model.link = "log", at = temp_seq, cen = init_cen)
  pooled_mmt <- temp_seq[which.min(cp_init$allRRfit)]
  cat("  Pooled MMT:", round(pooled_mmt, 1), "°C\n")
  
  # Get pooled RRs at percentiles
  pooled_p1  <- median(sapply(region_pcts_list, function(x) x[1]), na.rm = TRUE)
  pooled_p99 <- median(sapply(region_pcts_list, function(x) x[5]), na.rm = TRUE)
  
  cp_rr <- crosspred(cb_pred, coef = pooled_coef, vcov = pooled_vcov,
                     model.link = "log", at = c(pooled_p1, pooled_p99), cen = pooled_mmt)
  
  heat_rr <- cp_rr$allRRfit[2]
  heat_lo <- cp_rr$allRRlow[2]
  heat_hi <- cp_rr$allRRhigh[2]
  cold_rr <- cp_rr$allRRfit[1]
  cold_lo <- cp_rr$allRRlow[1]
  cold_hi <- cp_rr$allRRhigh[1]
  
  cat("  Heat P99 RR:", round(heat_rr, 3), "(", round(heat_lo, 3), "-", round(heat_hi, 3), ")\n")
  cat("  Cold P1  RR:", round(cold_rr, 3), "(", round(cold_lo, 3), "-", round(cold_hi, 3), ")\n")
  
  # Return log-RR and SE for Wald test
  heat_logrr <- log(heat_rr)
  heat_se    <- (log(heat_hi) - log(heat_lo)) / (2 * 1.96)
  cold_logrr <- log(cold_rr)
  cold_se    <- (log(cold_hi) - log(cold_lo)) / (2 * 1.96)
  
  list(
    period = period_label,
    n_regions = n_valid,
    mmt = round(pooled_mmt, 1),
    heat = list(rr = heat_rr, ci_lo = heat_lo, ci_hi = heat_hi,
                logrr = heat_logrr, se = heat_se),
    cold = list(rr = cold_rr, ci_lo = cold_lo, ci_hi = cold_hi,
                logrr = cold_logrr, se = cold_se)
  )
}

# --- Fit each period ---
period_results <- list()
for (pname in names(periods)) {
  p <- periods[[pname]]
  dt_sub <- data[year %in% p$years]
  period_results[[pname]] <- fit_period(dt_sub, p$label)
}

# --- Wald test for equality of log-RR between periods ---
cat("\n--- Wald test for period equality ---\n")

wald_test <- function(est1, se1, est2, se2) {
  diff <- est1 - est2
  se_diff <- sqrt(se1^2 + se2^2)
  z <- diff / se_diff
  p <- 2 * pnorm(abs(z), lower.tail = FALSE)
  list(diff = diff, se_diff = se_diff, z = z, p = p)
}

pre  <- period_results$pre_pandemic
post <- period_results$post_pandemic

heat_test <- wald_test(pre$heat$logrr, pre$heat$se, post$heat$logrr, post$heat$se)
cold_test <- wald_test(pre$cold$logrr, pre$cold$se, post$cold$logrr, post$cold$se)

cat("  Heat: z =", round(heat_test$z, 3), ", p =", round(heat_test$p, 3), "\n")
cat("  Cold: z =", round(cold_test$z, 3), ", p =", round(cold_test$p, 3), "\n")

# --- Also compute pandemic-excluded burden estimate ---
# Fit burden on 2010-2019 + 2022-2024 combined using main RR curves
cat("\n--- Pandemic-excluded period statistics ---\n")
pandemic_excl <- data[!year %in% c(2020, 2021)]
total_deaths_excl <- sum(pandemic_excl$deaths, na.rm = TRUE)
n_days_excl <- nrow(pandemic_excl)
cat("  Total deaths (excl 2020-21):", format(total_deaths_excl, big.mark = ","), "\n")
cat("  Total region-days:", format(n_days_excl, big.mark = ","), "\n")

# --- Save JSON ---
result <- list(
  analysis_date = Sys.time(),
  exposure_type = EXPOSURE_TYPE,
  pre_pandemic = period_results$pre_pandemic,
  post_pandemic = period_results$post_pandemic,
  wald_test = list(
    heat = list(z = heat_test$z, p = heat_test$p),
    cold = list(z = cold_test$z, p = cold_test$p)
  ),
  pandemic_excluded = list(
    total_deaths = total_deaths_excl,
    n_region_days = n_days_excl
  )
)

out_file <- file.path(OUTPUT_DIR, "period_comparison_intermediate.json")
write_json(result, out_file, auto_unbox = TRUE, pretty = TRUE, digits = 6)
cat("\nSaved:", out_file, "\n")
cat("Done.\n")
