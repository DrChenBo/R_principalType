# Replication code

This directory archives the original analysis code of the accompanying
manuscript verbatim (from `analysis/` of the project repository and the
author's local working archive). The scripts are **not** written against the
installed `principalType` package: they load their own function libraries via
`source("PS_Functions.R")` and `source("PS_Sensitivity_Functions.R")`, and
define `GenerateData`, `EstimateEffects`, `EstimateEffects_flex`,
`CalculateBootstrapCI`, `TippingPointAnalysis`, and `PlotTippingPoint` locally.

## Contents

| Path | What it contains |
| --- | --- |
| `PS_Functions.R` | Data-generating process (`GenerateData`) matching the paper's simulation model; implementations of the weighting (`WeightingS`) and doubly robust (`DRest`) estimators (plus `MatchImp` and `GLM model` variants), analytic variance, and `CalculateBootstrapCI` |
| `PS_Sensitivity_Functions.R` | Tipping-point sensitivity analysis and heat-map plotting (`TippingPointAnalysis`, `PlotTippingPoint`), with the complier proportion as an additional sensitivity dimension |
| `OPT_Analysis.R`, `OPT_Sensitivity_Analysis.r` | Main OPT data analysis (Yes/No recoding, 368 complete cases, naive / weighting / double-robust estimates with analytic CIs) and tipping-point sensitivity analysis |
| `OPT_PS_Analysis_Results.csv`, `OPT_PS_Analysis_Results_CZ.csv` | Archived OPT result tables |
| `OPT数据分析.r`, `OPT数据分析_CZ.R`, `PS_Functions_CZ.R`, `verify_CZ.R`, `diag_*.R`, `getdeps.R`, `install_pkgs.sh`, `README_新文件说明.txt` | Auxiliary implementations, alternative analysis runs, and diagnostics retained unchanged |
| `pstrata_server.R`, `pstrata_check_tmp.R` | PStrata Bayesian principal-stratification comparison on the OPT data |
| `simulation/Simulation_Analysis.R` | Main simulation driver: 10,000 replicates, `n = 100`, true complier effect `1.6`, analytic CIs, parallel `foreach`, bias/MSE/coverage summary, and density plot |
| `simulation/CI_Summary_AnalyticalCI_n100.csv` | Archived simulation summary table (bias, MSE, CI coverage, power for `WeightingS` and `DRest`) |
| `simulation/PS type without mono_Sensitive.r` | Simulation under violations of Assumptions 3 and 4 (`d1 = 0.5`, `d0 = -0.5`) and tipping-point heat maps (`facet` plots) |
| `simulation/PS type without monotony.R`, `simulation/principal_type_vs_hypothetical_strategy.R`, `simulation/principal_type_simulation.R` | Early monolithic simulation archive and didactic illustrations of principal types and potential outcomes |
| `cross-check/` | Scripts comparing the original implementation with the CRAN `principalType` package on identical inputs, grids, and seeds (`run_src.R`, `run_pkg.R`, `compare.R`, `check_two_bugs.R`, `verify_details.R`, `prep_opt_data.R`, `run_all.sh`) |

## Relationship to the `principalType` package

- The `principalType` package at the root of this repository is the CRAN-ready
  implementation of the two estimators, bootstrap confidence intervals, and
  tipping-point sensitivity analysis.
- Cross-checks archived in `cross-check/` show that the two implementations
  agree to machine precision once the allocation probability is aligned.
- The original scripts use `p_treat = 0.5` (the design allocation probability),
  whereas `principalType::EstimateEffects()` defaults to `mean(data$TrtA)`
  (0.486413 in the 368 complete-case OPT analysis). To reproduce the paper's
  numbers through the package, pass `p_treat = 0.5` explicitly.

## Running

All scripts `source()` the function libraries relative to the current working
directory, so start from `replication/`:

```r
setwd("replication")
source("OPT_Analysis.R", encoding = "UTF-8")            # OPT illustration
source("simulation/Simulation_Analysis.R", encoding = "UTF-8")  # 10,000-replicate simulation
```

`simulation/Simulation_Analysis.R` uses `doSNOW`/`doRNG` parallel workers with
seed 999 and writes results and PDF figures to `output/`.
