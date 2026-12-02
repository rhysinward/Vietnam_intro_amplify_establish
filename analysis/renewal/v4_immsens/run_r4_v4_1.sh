#!/bin/bash
cd /Users/rhysinward/Documents/Chapter_1_Vietnam/data_for_renweal || exit 1
export V4_DIRBASE=results_renewal_v4_1_
LOG=v4/r4_run_log.txt; : > "$LOG"
run() { echo "=== $(date '+%T') START: $* ===" | tee -a "$LOG"; Rscript "$@" >> "$LOG" 2>&1; echo "=== $(date '+%T') END (rc=$?): $* ===" | tee -a "$LOG"; }
NUIS_TREES=120 NUIS_CF_TREES=60 NUIS_CF_REASSIGN=20 run v4/nuisance_parameter_sensitivity_v4.R final
run v4/regen_settings_v4.R final
run v4/make_manifest_v4.R final
run v4/make_manifest_v4.R y2017
run v4/make_manifest_v4.R y2019
run v4/audit_report_v4.R
echo "R4 ALL DONE $(date '+%T')" | tee -a "$LOG"
