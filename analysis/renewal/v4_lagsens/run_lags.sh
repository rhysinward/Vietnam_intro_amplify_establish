#!/bin/bash
# Re-run the primary renewal analysis once per climate lag (-1..3 months; 1 = primary).
cd ~/Chapter_1_Vietnam/data_for_renweal
for lag in 1 m1 0 2 3; do
  V4_RENV=$PWD/v4_lagsens/model_input/regional_weekly_renv_lag$lag.csv V4_TAG=_lag$lag \
    Rscript v4/run_renewal_v4.R final > v4_lagsens/run_lag$lag.log 2>&1
done
