#!/bin/bash
# ==============================================================================
# v4 orchestration — runs the remaining pipeline SEQUENTIALLY (no core
# oversubscription). Full-period production run is launched separately first.
# Full calibration robustness is run for the PRIMARY (final) period only;
# restricted periods report single-calibration diagnostics from their run.
# Continues past individual failures; logs everything to v4/run_log.txt.
# ==============================================================================
cd /Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_renweal || exit 1
LOG=v4/run_log.txt
: > "$LOG"
run() {
  echo "=== $(date '+%F %T') START: $* ===" | tee -a "$LOG"
  Rscript "$@" >> "$LOG" 2>&1
  echo "=== $(date '+%F %T') END (rc=$?): $* ===" | tee -a "$LOG"
}

# ---- full-period (primary) run + sensitivities (R2 rerun) ----
run v4/run_renewal_v4.R final
run v4/timing_counterfactual_v4.R final
run v4/observation_model_v4.R final
run v4/make_manifest_v4.R final

# ---- restricted-period sensitivity: 2017 onward ----
run v4/run_renewal_v4.R y2017
run v4/timing_counterfactual_v4.R y2017
run v4/observation_model_v4.R y2017
run v4/make_manifest_v4.R y2017

# ---- restricted-period sensitivity: 2019 onward ----
run v4/run_renewal_v4.R y2019
run v4/timing_counterfactual_v4.R y2019
run v4/observation_model_v4.R y2019
run v4/make_manifest_v4.R y2019

# ---- area-weighted R_env sensitivity (final period; audit R2) ----
V4_TAG=_areaweighted V4_RENV=regional_weekly_renv.csv run v4/run_renewal_v4.R final

# ---- calibration robustness (primary period only; longest job) ----
run v4/calibration_robustness_v4.R final

# ---- final audit ----
run v4/audit_report_v4.R
echo "ALL DONE $(date '+%F %T')" | tee -a "$LOG"
