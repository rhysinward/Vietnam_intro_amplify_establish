#!/bin/bash
# ==============================================================================
# v4_1 (audit R3) regeneration — writes into results_renewal_v4_1_* via V4_DIRBASE.
# The main full-period simulation is NOT rerun (establishment-only params are
# unchanged); its outputs were copied. This regenerates the calibration profiles,
# nuisance sensitivity, manifests, methods and audit only.
# ==============================================================================
cd /Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_renweal || exit 1
export V4_DIRBASE=results_renewal_v4_1_
LOG=v4/r3_run_log.txt
: > "$LOG"
run() {
  echo "=== $(date '+%F %T') START: $* ===" | tee -a "$LOG"
  Rscript "$@" >> "$LOG" 2>&1
  echo "=== $(date '+%F %T') END (rc=$?): $* ===" | tee -a "$LOG"
}
run v4/calibration_robustness_v4.R final       # est-only profiles + subset restart + dual-target
run v4/nuisance_parameter_sensitivity_v4.R final
run v4/make_manifest_v4.R final                # methods_from_code.md + run_manifest.yaml
run v4/make_manifest_v4.R y2017                # amplification_interpretable = FALSE
run v4/make_manifest_v4.R y2019                # amplification_interpretable = FALSE
run v4/audit_report_v4.R                       # AUDIT_REPORT.md + observed_vs_model_validation.csv
echo "R3 ALL DONE $(date '+%F %T')" | tee -a "$LOG"
