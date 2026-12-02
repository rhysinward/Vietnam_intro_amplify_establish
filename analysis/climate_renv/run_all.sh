#!/bin/bash
# Whole pipeline, start to finish, on bio-lp-dl02. Step 0 needs a Climate Data Store key in ~/.cdsapirc.
set -e
cd ~/Chapter_1_Vietnam/renv_pipeline && mkdir -p results
~/miniforge3/bin/python 00_download_era5.py          # ERA5 monthly temperature and rainfall
python3 -I 01_province_climate.py                    # province-month climate + population
Rscript 02_fit_calibration.R                         # suitability coefficients
python3 -I 03_regional_suitability.py                # monthly suitability, three Vietnam regions
Rscript 04_weekly_renv.R                             # weekly R_env inputs
bash 05_run_renewal.sh                               # renewal model: primary + lag and area sensitivities
Rscript 06_counterfactual.R                          # no genotype effect, lag x susceptibility
Rscript 07_beta_sensitivity.R                        # beta_geno vs susceptibility, alpha and k
