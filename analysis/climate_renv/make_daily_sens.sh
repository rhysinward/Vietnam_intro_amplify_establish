#!/bin/bash
# Daily-input versions of steps 6 (counterfactual) and 7 (beta sensitivity).
set -e
P=~/Chapter_1_Vietnam/renv_pipeline; cd $P
for t in T4_P6 T4_P4 T2_P6 T6_P8 T0_P6; do
  src=$P/model_input_daily$( [ $t = T4_P6 ] || echo _$t )/regional_weekly_renv_population_weighted.csv
  cp $src $P/model_input_daily/renv_pair_$t.csv
done
sed -e 's#results_renewal_simple_v4_final_refit_lag1#../refit_daily/data_for_renweal/results_renewal_simple_v4_final#' \
    -e 's#runs <- expand.grid(lag = -1:3,#runs <- expand.grid(lag = c("T4_P6", "T4_P4", "T2_P6", "T6_P8", "T0_P6"),#' \
    -e 's#data.frame(lag = 1, s0_2V = 1#data.frame(lag = "T4_P6", s0_2V = 1#' \
    -e 's#file.path(pipe, "model_input",#file.path(pipe, "model_input_daily",#' \
    -e 's#sprintf("regional_weekly_renv_lag%s.csv", sub("-", "m", lag))#sprintf("renv_pair_%s.csv", lag)#' \
    -e 's#"lag %+d  S0(2V)#"lags %s  S0(2V)#' \
    -e 's#tibble(lag_months = lag,#tibble(lag_pair = lag,#' \
    -e 's#counterfactual_no_genotype_effect.csv#counterfactual_no_genotype_effect_daily.csv#' 06_counterfactual.R > 06b_counterfactual_daily.R
sed -e 's#results_renewal_simple_v4_final_refit_lag1#../refit_daily/data_for_renweal/results_renewal_simple_v4_final#' \
    -e 's#file.path(pipe, "model_input", "regional_weekly_renv_lag1.csv")#file.path(pipe, "model_input_daily", "regional_weekly_renv_population_weighted.csv")#' \
    -e 's#beta_sensitivity.csv#beta_sensitivity_daily.csv#' 07_beta_sensitivity.R > 07b_beta_sensitivity_daily.R
grep -c "model_input_daily" 06b_counterfactual_daily.R 07b_beta_sensitivity_daily.R
nohup bash -c "Rscript 06b_counterfactual_daily.R > results/06b.log 2>&1; Rscript 07b_beta_sensitivity_daily.R > results/07b.log 2>&1; date > results/daily_sens.done" > /dev/null 2>&1 < /dev/null &
echo started
