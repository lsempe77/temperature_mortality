# =============================================================================
# run_full_pipeline.ps1
# Complete Analysis Pipeline - ALL 19 R scripts, Phase 1 to 4
# =============================================================================
# Usage:
#   .\run_full_pipeline.ps1 -Level intermediate
#   .\run_full_pipeline.ps1 -Level immediate
# =============================================================================

param(
    [Parameter(Mandatory=$true)]
    [ValidateSet("intermediate", "immediate")]
    [string]$Level
)

$ErrorActionPreference = "Continue"
$RSCRIPT = "C:\Program Files\R\R-4.4.1\bin\Rscript.exe"
$BASE_DIR = Split-Path -Parent $MyInvocation.MyCommand.Path
$LOG_FILE = Join-Path $BASE_DIR "pipeline_${Level}_$(Get-Date -Format 'yyyyMMdd_HHmmss').log"

function Run-Script {
    param([string]$Dir, [string]$Script, [string]$Label, [string]$Arg)
    
    Write-Host "  [$Label] $Script $Arg ..." -ForegroundColor White
    $t = Get-Date
    Set-Location (Join-Path $BASE_DIR $Dir)
    
    $output = & $RSCRIPT $Script $Arg 2>&1
    $exitCode = $LASTEXITCODE
    $duration = [math]::Round(((Get-Date) - $t).TotalMinutes, 1)
    
    if ($exitCode -eq 0) {
        $status = "OK"
        $color = "Green"
    } else {
        $status = "FAIL"
        $color = "Red"
    }
    
    # Log last 5 lines of output
    $lastLines = ($output | Select-Object -Last 5) -join "`n"
    
    Write-Host "    [$status] $duration min" -ForegroundColor $color
    "[$status] $Script $Arg | ${duration}m | $(Get-Date -Format 'HH:mm:ss')" | Out-File $LOG_FILE -Append
    
    if ($exitCode -ne 0) {
        Write-Host "    Last output:" -ForegroundColor Red
        $output | Select-Object -Last 10 | ForEach-Object { Write-Host "      $_" -ForegroundColor DarkRed }
    }
    
    return @{ script=$Script; success=($exitCode -eq 0); duration=$duration }
}

# =============================================================================
Write-Host "=============================================================" -ForegroundColor Cyan
Write-Host "FULL PIPELINE: $Level" -ForegroundColor Cyan
Write-Host "Started: $(Get-Date)" -ForegroundColor Gray
Write-Host "Log: $LOG_FILE" -ForegroundColor Gray
Write-Host "=============================================================" -ForegroundColor Cyan
"Pipeline started: $(Get-Date) | Level: $Level" | Out-File $LOG_FILE

$startTime = Get-Date
$results = @()

# =========================================================================
# PHASE 1: Core DLNM Analysis (sequential — downstream scripts depend on 01_dlnm)
# =========================================================================
Write-Host "`n--- PHASE 1: Core DLNM Analysis ---" -ForegroundColor Magenta

# 1. Main DLNM (MUST run first — produces pooled coefs/MMT for burden/excess)
$results += Run-Script "phase1_r" "01_dlnm_analysis_v2.R"      "1/19" $Level

# 2-3. Burden scripts (depend on 01_dlnm pooled results)
$results += Run-Script "phase1_r" "01b_attributable_burden.R"    "2/19" $Level
$results += Run-Script "phase1_r" "01b_attributable_burden_mc.R" "3/19" $Level

# 4. YLL (depends on 01b + 01b_mc)
$results += Run-Script "phase1_r" "01c_yll_calculation.R"        "4/19" $Level

# 5. Under-60 comparison (independent model, but run after main)
$results += Run-Script "phase1_r" "01_dlnm_analysis_18_59.R"    "5/19" $Level

# 6. Case-crossover (independent, but Phase 1)
$results += Run-Script "phase1_r" "01d_case_crossover.R"         "6/19" $Level

# 7. Excess mortality (loads pooled results from 01_dlnm)
$results += Run-Script "phase1_r" "01e_excess_mortality.R"       "7/19" $Level

# =========================================================================
# PHASE 2: Robustness (all independent — each fits own models)
# =========================================================================
Write-Host "`n--- PHASE 2: Robustness Checks ---" -ForegroundColor Magenta

$results += Run-Script "phase2_r" "02a_sensitivity.R"            "8/19"  $Level
$results += Run-Script "phase2_r" "02a_temporal_df_sensitivity.R" "9/19"  $Level
$results += Run-Script "phase2_r" "02b_harvesting.R"             "10/19" $Level
$results += Run-Script "phase2_r" "02c_heatwave.R"               "11/19" $Level

# =========================================================================
# PHASE 3: Confounding Controls
# =========================================================================
Write-Host "`n--- PHASE 3: Confounding Controls ---" -ForegroundColor Magenta

$results += Run-Script "phase3_r" "03a_supplementary.R"          "12/19" $Level

# =========================================================================
# PHASE 4: Heterogeneity & Stratification
# =========================================================================
Write-Host "`n--- PHASE 4: Heterogeneity ---" -ForegroundColor Magenta

$results += Run-Script "phase4_r" "04a_meta_regression.R"        "13/19" $Level
$results += Run-Script "phase4_r" "04b_age_stratification.R"     "14/19" $Level
$results += Run-Script "phase4_r" "04c_sex_stratification.R"     "15/19" $Level
$results += Run-Script "phase4_r" "04d_cause_stratification.R"   "16/19" $Level
$results += Run-Script "phase4_r" "04e_interaction_metareg.R"    "17/19" $Level
$results += Run-Script "phase4_r" "04f_stratification.R"         "18/19" $Level

# 04f_ac_metareg.R only works on intermediate (hardcoded)
if ($Level -eq "intermediate") {
    $results += Run-Script "phase4_r" "04f_ac_metareg.R"         "19/19" $Level
} else {
    Write-Host "  [19/19] 04f_ac_metareg.R -- SKIPPED, intermediate only" -ForegroundColor DarkGray
}

# =========================================================================
# SUMMARY
# =========================================================================
$endTime = Get-Date
$totalMin = [math]::Round(($endTime - $startTime).TotalMinutes, 1)
$nOK = ($results | Where-Object { $_.success }).Count
$nTotal = $results.Count

Write-Host ""
Write-Host "=============================================================" -ForegroundColor Cyan
Write-Host "PIPELINE COMPLETE: $Level" -ForegroundColor Cyan
Write-Host "=============================================================" -ForegroundColor Cyan
Write-Host "Total runtime: $totalMin minutes" -ForegroundColor White
if ($nOK -eq $nTotal) {
    Write-Host "Success: $nOK / $nTotal scripts" -ForegroundColor Green
} else {
    Write-Host "Success: $nOK / $nTotal scripts" -ForegroundColor Yellow
}
Write-Host ""

foreach ($r in $results) {
    if ($r.success) {
        $icon = "[OK]  "
        $color = "Green"
    } else {
        $icon = "[FAIL]"
        $color = "Red"
    }
    $scriptName = $r.script
    $dur = $r.duration
    Write-Host "  $icon $scriptName - $dur min" -ForegroundColor $color
}

$finishTime = Get-Date
Write-Host ""
Write-Host "Finished: $finishTime" -ForegroundColor Gray
Write-Host "Log saved: $LOG_FILE" -ForegroundColor Gray

$logLine = "Pipeline finished: $finishTime | $nOK of $nTotal OK | $totalMin min total"
$logLine | Out-File $LOG_FILE -Append

# Return to base
Set-Location $BASE_DIR
