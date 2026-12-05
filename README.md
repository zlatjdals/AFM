# Bayesian approximate factor model code

This repository contains simulation and empirical-analysis code for the paper

> Bayesian Estimation of the Eigenstructure in High-Dimensional Approximate Factor Models

The code implements a Bayesian approximate factor model based on a spiked-covariance/eigenstructure parameterization, together with simulation scripts and empirical analyses.

## Repository structure

```text
.
├── README.md
├── R/
│   ├── utils.R
│   └── pml_bai_ng_estimator.R
├── src/
│   ├── static_afm_sampler.cpp
│   └── gsiw_baseline_sampler.cpp
├── simulations/
│   ├── simulation_covariance_recovery.R
│   └── summarize_simulation.R
└── real_data/
    └── sp500/
        └── sp500_sector_loading_analysis.R
```

## R package dependencies

The simulation uses `Rcpp`, `RcppArmadillo`, `mvtnorm`, and `POET`. The summary script uses `dplyr` and `tidyr`.
The S&P 500 analysis also uses `tidyverse`, `tidyquant`, `lubridate`, `reshape2`, `viridis`, `dfms`, `rvest`, and `scales`.

## Simulation

Run one simulation replication from the repository root:

```bash
Rscript simulations/simulation_covariance_recovery.R 1 1 1 outputs/simulation/case1
```

Arguments are:

```text
seed_id p_index n_index output_dir
```

where `p_index` selects `p` from `{300, 500}` and `n_index` selects `n` from `{30, 40, 50}`.

Summarize all saved simulation files:

```bash
Rscript simulations/summarize_simulation.R outputs/simulation/case1 outputs/simulation/case1_summary.csv
```


## S&P 500 sector loading analysis

Run from the repository root:

```bash
Rscript real_data/sp500/sp500_sector_loading_analysis.R
```

This script downloads the S&P 500 constituent table from Wikipedia and monthly stock prices through `tidyquant`, estimates the proposed AFM loadings and saves heatmaps and loading tables under `outputs/sp500/`.

## Included comparison baselines

The repository includes additional baseline implementations used by the simulation and empirical scripts:

- `src/gsiw_baseline_sampler.cpp` for the gSIW baseline function `new_algorithm_gSIW()`
- `R/pml_bai_ng_estimator.R` for the PML baseline function `em_mm_joint()`

The scripts source these files automatically when they are present.


