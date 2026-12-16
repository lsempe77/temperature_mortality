library(jsonlite)

BASE <- "new_analysis"

rj <- function(path) {
  f <- file.path(BASE, path)
  if (!file.exists(f)) { cat("  *** MISSING:", f, "\n"); return(NULL) }
  fromJSON(f, simplifyVector = FALSE)
}

PASS <- 0; FAIL <- 0

chk <- function(val, lo, hi, label) {
  if (is.null(val) || length(val) == 0 || !is.finite(as.numeric(val))) {
    cat(sprintf("  !! FLAG: %s = NA/NULL\n", label)); FAIL <<- FAIL + 1; return(FALSE)
  }
  v <- as.numeric(val)
  if (v >= lo & v <= hi) {
    cat(sprintf("  OK   %s = %.4f\n", label, v)); PASS <<- PASS + 1
  } else {
    cat(sprintf("  !! FLAG: %s = %.4f  OUTSIDE [%.2f, %.2f]\n", label, v, lo, hi)); FAIL <<- FAIL + 1
  }
}

cat("\n================================================================\n")
cat("  RESULTS PLAUSIBILITY VALIDATION\n")
cat("================================================================\n\n")

# 1. MAIN DLNM (elderly)
for (lvl in c("intermediate", "immediate")) {
  cat(sprintf("--- [1] DLNM MAIN (%s) ---\n", lvl))
  d <- rj(sprintf("phase1_r/results/dlnm_r_%s_results_v2.json", lvl))
  if (is.null(d)) next
  p <- d$pooled
  chk(p$rr_heat_p99$rr,    1.00, 1.30, "Pooled heat RR(P99)")
  chk(p$rr_heat_p99$rr_lo, 0.90, 1.30, "  heat CI low")
  chk(p$rr_heat_p99$rr_hi, 1.00, 1.50, "  heat CI high")
  chk(p$rr_cold_p1$rr,     1.00, 1.60, "Pooled cold RR(P1)")
  chk(p$rr_cold_p1$rr_lo,  0.90, 1.60, "  cold CI low")
  chk(p$rr_cold_p1$rr_hi,  1.00, 2.00, "  cold CI high")
  chk(p$mmt, 18, 32, "Pooled MMT")
  chk(p$heterogeneity$I2_percent, 0, 100, "I2 (%)")
  cat(sprintf("  INFO: %d/%d regions in meta-analysis\n", p$n_regions, d$n_regions_total))
  rrs_h <- sapply(d$region_results, function(x) x$rr_p99)
  rrs_h <- rrs_h[is.finite(rrs_h)]
  rrs_c <- sapply(d$region_results, function(x) x$rr_p1)
  rrs_c <- rrs_c[is.finite(rrs_c)]
  cat(sprintf("  INFO: Regional heat RR range [%.3f, %.3f] n=%d\n", min(rrs_h), max(rrs_h), length(rrs_h)))
  cat(sprintf("  INFO: Regional cold RR range [%.3f, %.3f] n=%d\n", min(rrs_c), max(rrs_c), length(rrs_c)))
  if (any(rrs_h > 5)) { cat("  !! FLAG: Some heat RR > 5\n"); FAIL <<- FAIL + 1 }
  if (any(rrs_c > 5)) { cat("  !! FLAG: Some cold RR > 5\n"); FAIL <<- FAIL + 1 }
  cat("\n")
}

# 2. UNDER-60
for (lvl in c("intermediate", "immediate")) {
  cat(sprintf("--- [2] DLNM UNDER-60 (%s) ---\n", lvl))
  d <- rj(sprintf("phase1_r/results/dlnm_r_%s_under60_results.json", lvl))
  if (is.null(d)) next
  p <- d$pooled
  chk(p$rr_heat_p99$rr, 0.95, 1.20, "Pooled heat RR(P99)")
  chk(p$rr_cold_p1$rr,  0.95, 1.40, "Pooled cold RR(P1)")
  chk(p$mmt, 18, 32, "Pooled MMT")
  cat(sprintf("  INFO: %d regions\n", p$n_regions))
  cat("\n")
}

# 3. BURDEN (point estimates)
for (lvl in c("intermediate", "immediate")) {
  cat(sprintf("--- [3] BURDEN POINT (%s) ---\n", lvl))
  d <- rj(sprintf("phase1_r/results/attributable_burden_r_%s.json", lvl))
  if (is.null(d)) next
  n <- d$national
  if (!is.null(n)) {
    cat(sprintf("  INFO: Total attr deaths = %s\n", n$total_attributable_deaths))
    cat(sprintf("  INFO: Heat attr deaths  = %s\n", n$heat_attributable_deaths))
    cat(sprintf("  INFO: Cold attr deaths  = %s\n", n$cold_attributable_deaths))
    if (!is.null(n$total_af_pct)) chk(n$total_af_pct, 0.5, 20, "Total AF (%)")
    if (!is.null(n$heat_af_pct))  chk(n$heat_af_pct,  0, 10, "Heat AF (%)")
    if (!is.null(n$cold_af_pct))  chk(n$cold_af_pct,  0, 15, "Cold AF (%)")
  }
  cat("\n")
}

# 4. BURDEN MC (CIs)
for (lvl in c("intermediate", "immediate")) {
  cat(sprintf("--- [4] BURDEN MC (%s) ---\n", lvl))
  d <- rj(sprintf("phase1_r/results/attributable_burden_mc_%s.json", lvl))
  if (is.null(d)) next
  bt <- d$burden_total
  if (!is.null(bt)) {
    for (tp in c("heat", "cold", "total")) {
      b <- bt[[tp]]
      if (!is.null(b)) {
        lo <- b[["lo.2.5%"]]; hi <- b[["hi.97.5%"]]
        if (is.null(lo)) lo <- b$ci_lower
        if (is.null(hi)) hi <- b$ci_upper
        cat(sprintf("  INFO: %s burden: %.0f [%.0f, %.0f]\n", tp, b$mean, lo, hi))
        if (!is.null(lo) && lo > b$mean) { cat(sprintf("  !! FLAG: %s CI lower > mean\n", tp)); FAIL <<- FAIL + 1 }
        if (!is.null(hi) && hi < b$mean) { cat(sprintf("  !! FLAG: %s CI upper < mean\n", tp)); FAIL <<- FAIL + 1 }
      }
    }
  }
  af <- d$af_percent
  if (!is.null(af)) {
    for (tp in c("heat", "cold", "total")) {
      a <- af[[tp]]
      if (!is.null(a)) {
        mn <- if (!is.null(a$mean)) a$mean else a
        chk(mn, 0, 20, sprintf("%s AF%% mean", tp))
      }
    }
  }
  cat("\n")
}

# 5. YLL
for (lvl in c("intermediate", "immediate")) {
  cat(sprintf("--- [5] YLL (%s) ---\n", lvl))
  d <- rj(sprintf("phase1_r/results/yll_r_%s.json", lvl))
  if (is.null(d)) next
  n <- d$national
  if (!is.null(n)) {
    cat(sprintf("  INFO: Total YLL = %.0f (%.0f heat + %.0f cold)\n", n$yll_total, n$yll_heat, n$yll_cold))
    chk(n$yll_per_death, 1, 30, "YLL per death")
    cat(sprintf("  INFO: Annual YLL = %.0f [%.0f, %.0f]\n", n$annual_yll_total, n$annual_yll_total_ci_lo, n$annual_yll_total_ci_hi))
    if (!is.null(n$yll_total_ci_lo) && n$yll_total_ci_lo > n$yll_total) { cat("  !! FLAG: YLL CI lower > point\n"); FAIL <<- FAIL + 1 }
    chk(n$yll_rate_total_per_100k, 1, 50000, "YLL rate per 100k")
  }
  cat("\n")
}

# 6. SENSITIVITY
for (lvl in c("intermediate", "immediate")) {
  cat(sprintf("--- [6] SENSITIVITY (%s) ---\n", lvl))
  d <- rj(sprintf("phase2_r/results/sensitivity_r_%s.json", lvl))
  if (is.null(d)) next
  for (nm in names(d$lag_sensitivity)) {
    ls <- d$lag_sensitivity[[nm]]
    if (!is.null(ls$rr_p99)) chk(ls$rr_p99, 0.90, 1.50, sprintf("%s heat RR", nm))
  }
  for (nm in names(d$df_sensitivity)) {
    ds <- d$df_sensitivity[[nm]]
    if (!is.null(ds$rr_p99)) chk(ds$rr_p99, 0.90, 1.50, sprintf("%s heat RR", nm))
  }
  cat("\n")
}

# 7. HEATWAVE
for (lvl in c("intermediate", "immediate")) {
  cat(sprintf("--- [7] HEATWAVE (%s) ---\n", lvl))
  d <- rj(sprintf("phase2_r/results/heatwave_r_%s.json", lvl))
  if (is.null(d)) next
  r <- d$results
  if (!is.null(r)) {
    chk(r$heatwave_rr, 1.00, 2.00, "Heatwave RR")
    cat(sprintf("  INFO: %d regions, %.1f%% heatwave days\n", r$n_regions, r$pct_heatwave))
    cat(sprintf("  INFO: RR = %.3f [%.3f, %.3f]\n", r$heatwave_rr, r$heatwave_ci_low, r$heatwave_ci_high))
  }
  cat("\n")
}

# 8. HARVESTING
for (lvl in c("intermediate", "immediate")) {
  cat(sprintf("--- [8] HARVESTING (%s) ---\n", lvl))
  d <- rj(sprintf("phase2_r/results/harvesting_r_%s.json", lvl))
  if (is.null(d)) next
  for (nm in names(d$results)) {
    if (nm == "summary") next
    r <- d$results[[nm]]
    if (!is.null(r$pooled_rr_cold)) chk(r$pooled_rr_cold, 0.80, 1.80, sprintf("%s cold RR", nm))
    if (!is.null(r$pooled_rr_heat)) chk(r$pooled_rr_heat, 0.80, 1.60, sprintf("%s heat RR", nm))
  }
  cat("\n")
}

# 9. META-REGRESSION
for (lvl in c("intermediate", "immediate")) {
  cat(sprintf("--- [9] META-REGRESSION (%s) ---\n", lvl))
  d <- rj(sprintf("phase4_r/results/meta_regression_%s.json", lvl))
  if (is.null(d)) next
  cat(sprintf("  INFO: %d regions\n", d$n_regions))
  if (!is.null(d$moderators)) {
    for (mod in names(d$moderators)) {
      m <- d$moderators[[mod]]
      if (!is.null(m$heat_coef)) cat(sprintf("  INFO: %s -> heat coef=%.4f, p=%.4f\n", mod, m$heat_coef, m$heat_p))
    }
  }
  cat("\n")
}

# 10. STRATIFICATION (age, sex, cause)
for (strat in c("age", "sex", "cause")) {
  for (lvl in c("intermediate", "immediate")) {
    cat(sprintf("--- [10] %s STRAT (%s) ---\n", toupper(strat), lvl))
    d <- rj(sprintf("phase4_r/results/%s_stratification_%s.json", strat, lvl))
    if (is.null(d)) next
    g <- d[[paste0(strat, "_groups")]]
    if (!is.null(g)) {
      for (gn in names(g)) {
        gg <- g[[gn]]
        if (!is.null(gg$rr_heat)) chk(gg$rr_heat, 0.80, 2.00, sprintf("%s heat RR", gn))
        if (!is.null(gg$rr_cold)) chk(gg$rr_cold, 0.80, 2.50, sprintf("%s cold RR", gn))
        if (!is.null(gg$n_regions)) cat(sprintf("  INFO: %s: %d regions\n", gn, gg$n_regions))
      }
    }
    cat("\n")
  }
}

# 11. STRATIFICATION_R (macro_region)
for (lvl in c("intermediate", "immediate")) {
  cat(sprintf("--- [11] STRATIFICATION_R (%s) ---\n", lvl))
  d <- rj(sprintf("phase4_r/results/stratification_r_%s.json", lvl))
  if (is.null(d)) next
  if (!is.null(d$macro_region) && length(d$macro_region) > 0) {
    for (mr in names(d$macro_region)) {
      r <- d$macro_region[[mr]]
      if (!is.null(r$rr_heat)) chk(r$rr_heat, 0.80, 2.50, sprintf("%s heat RR", mr))
    }
  } else {
    cat("  INFO: No macro_region results (empty)\n")
  }
  cat("\n")
}

# 12. INTERACTION METAREG
cat("--- [12] INTERACTION METAREG (intermediate) ---\n")
d <- rj("phase4_r/results/interaction_metareg_intermediate.json")
if (!is.null(d)) {
  cat(sprintf("  INFO: %d observations\n", d$n_observations))
  if (!is.null(d$models)) {
    for (nm in names(d$models)) {
      m <- d$models[[nm]]
      if (!is.null(m$AIC)) cat(sprintf("  INFO: Model '%s' AIC=%.1f\n", nm, m$AIC))
    }
  }
}
cat("\n")

# SUMMARY
cat("================================================================\n")
cat(sprintf("VALIDATION COMPLETE: %d PASS, %d FLAG\n", PASS, FAIL))
cat("================================================================\n")
if (FAIL == 0) {
  cat("All values in plausible ranges.\n")
} else {
  cat("Review flagged items above.\n")
}
