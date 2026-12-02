#!/bin/bash
# Step 5. Renewal model: calibrate and simulate once per R_env input.
# lag1 is the primary analysis; the other lags and the area-weighted input are sensitivities.
cd ~/Chapter_1_Vietnam/data_for_renweal
in=~/Chapter_1_Vietnam/renv_pipeline/model_input
for run in lag1 lagm1 lag0 lag2 lag3 lag1_area_weighted; do
  V4_RENV=$in/regional_weekly_renv_$run.csv V4_TAG=_refit_$run \
    Rscript v4/run_renewal_v4.R final > ~/Chapter_1_Vietnam/renv_pipeline/results/renewal_$run.log 2>&1
done
