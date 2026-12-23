# Replication code

This directory archives the original analysis code of the accompanying
manuscript verbatim from the project repository. The scripts are **not**
written against the installed `principalType` package: they load their own
function libraries via `source("PS_Functions.R")` and
`source("PS_Sensitivity_Functions.R")`, and define `GenerateData`,
`EstimateEffects`, `EstimateEffects_flex`, `CalculateBootstrapCI`,
`TippingPointAnalysis`, and `PlotTippingPoint` locally.

## Contents

| Path | What it contains |
| --- | --- |
| `PS_Functions.R` | Data-generating process (`GenerateData`) matching the paper's simulation model; implementations of the weighting (`WeightingS`) and doubly robust (`DRest`) estimators (plus `MatchImp` and `GLM model` variants), analytic variance, and `CalculateBootstrapCI` |
| `PS_Sensitivity_Functions.R` | Tipping-point sensitivity analysis and heat-map plotting (`TippingPointAnalysis`, `PlotTippingPoint`), with the complier proportion as an additional sensitivity dimension |
| `OPT_Analysis.R` | Main OPT data analysis: Yes/No recoding, 368 complete cases, naive / weighting / double-robust estimates with analytic CIs, and tipping-point analysis |
| `OPT_PS_Analysis_Results.csv`, `OPT_PS_Analysis_Results_CZ.csv` | Archived OPT result tables |
| `OPT数据分析.r`, `OPT数据分析_CZ.R`, `PS_Functions_CZ.R`, `verify_CZ.R`, `diag_*.R`, `getdeps.R`, `install_pkgs.sh`, `README_新文件说明.txt` | Auxiliary implementations, alternative analysis runs, and diagnostics retained unchanged |
| `simulation/principal_type_simulation.R` | Didactic illustration of principal types, potential intercurrent events, and potential outcomes (`n = 20`) |
| `cross-check/` | Scripts comparing the original implementation with the CRAN `principalType` package on identical inputs, grids, and seeds (`run_src.R`, `run_pkg.R`, `compare.R`, `check_two_bugs.R`, `verify_details.R`, `prep_opt_data.R`, `run_all.sh`) |

The driver script that generated the manuscript's 10,000-replicate simulation
summary (bias, MSE, coverage, and the density/tipping-point figures) is not
present in the source repository; the simulation data-generating process and
both estimators needed to reproduce it are in `PS_Functions.R` and
`PS_Sensitivity_Functions.R`.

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

## Running the OPT analysis

From this directory, with R packages `medicaldata`, `tidyverse`, `MatchIt`,
`optmatch`, `foreach`, and `ggplot2` available:

```r
setwd("replication")
source("OPT_Analysis.R", encoding = "UTF-8")
```
