# _patch_age_pvalues.R
# Adds age_interaction (Wald test p-values) to existing age_stratification JSONs
# This avoids re-running the full DLNM pipeline.

library(jsonlite)

# Locate results directory relative to this script or cwd
SCRIPT_DIR <- local({
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("--file=", args, value = TRUE)
  if (length(file_arg) > 0) {
    dirname(normalizePath(sub("--file=", "", file_arg)))
  } else {
    getwd()
  }
})
results_dir <- file.path(SCRIPT_DIR, "results")

for (exp_type in c("intermediate", "immediate")) {
  json_path <- file.path(results_dir, paste0("age_stratification_", exp_type, ".json"))
  if (!file.exists(json_path)) {
    cat("SKIP:", json_path, "(not found)\n")
    next
  }
  
  dat <- fromJSON(json_path, simplifyDataFrame = FALSE)
  
  # Extract age_comparison rows
  comp <- dat$age_comparison
  # Find 60-69 and 80+
  idx_60 <- which(sapply(comp, function(x) x$age_group) == "age_60_69")
  idx_80 <- which(sapply(comp, function(x) x$age_group) == "age_80plus")
  
  if (length(idx_60) == 0 || length(idx_80) == 0) {
    cat("SKIP:", exp_type, "- missing age groups in comparison\n")
    next
  }
  
  r60 <- comp[[idx_60]]
  r80 <- comp[[idx_80]]
  
  # Wald z-test: 80+ vs 60-69
  heat_diff    <- r80$heat_log_rr - r60$heat_log_rr
  heat_diff_se <- sqrt(r80$heat_se^2 + r60$heat_se^2)
  heat_z       <- heat_diff / heat_diff_se
  heat_p       <- 2 * (1 - pnorm(abs(heat_z)))
  
  cold_diff    <- r80$cold_log_rr - r60$cold_log_rr
  cold_diff_se <- sqrt(r80$cold_se^2 + r60$cold_se^2)
  cold_z       <- cold_diff / cold_diff_se
  cold_p       <- 2 * (1 - pnorm(abs(cold_z)))
  
  cat(sprintf("\n%s:\n", exp_type))
  cat(sprintf("  Heat: diff=%.6f, SE=%.6f, Z=%.4f, p=%.6f\n", heat_diff, heat_diff_se, heat_z, heat_p))
  cat(sprintf("  Cold: diff=%.6f, SE=%.6f, Z=%.4f, p=%.6f\n", cold_diff, cold_diff_se, cold_z, cold_p))
  
  # Add age_interaction to the JSON
  dat$age_interaction <- list(
    heat_diff    = heat_diff,
    heat_diff_se = heat_diff_se,
    heat_p       = heat_p,
    cold_diff    = cold_diff,
    cold_diff_se = cold_diff_se,
    cold_p       = cold_p,
    heat_rrr     = exp(heat_diff),
    cold_rrr     = exp(cold_diff)
  )
  
  write_json(dat, json_path, auto_unbox = TRUE, pretty = TRUE, digits = 6)
  cat("  Updated:", json_path, "\n")
}

cat("\nDone!\n")
