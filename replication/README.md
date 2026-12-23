# Replication code for the OPT data analysis

This directory contains the original analysis scripts used for the OPT
illustration in the accompanying manuscript, archived verbatim from
`analysis/opt/` of the project repository. They are **not** written against the
installed `principalType` package: they load their own function libraries via
`source("PS_Functions.R")` and `source("PS_Sensitivity_Functions.R")`, and use
`EstimateEffects` / `EstimateEffects_flex`, `CalculateBootstrapCI`,
`TippingPointAnalysis`, and `PlotTippingPoint` from those files.

## Relationship to the `principalType` package

- The `principalType` package at the root of this repository is the CRAN-ready
  implementation of the weighting and double-robust estimators, bootstrap
  confidence intervals, and tipping-point sensitivity analysis.
- The scripts here preserve the exact code path used to produce the paper's OPT
  results. Numerical cross-checks between the two implementations (in
  `analysis/cross-check/` of the project repository) show agreement to machine
  precision once the allocation probability is aligned.
- One important detail: the original scripts use `p_treat = 0.5` (the design
  allocation probability), whereas `principalType::EstimateEffects()` defaults
  to `mean(data$TrtA)` (0.486413 in the 368 complete-case OPT analysis). To
  reproduce the paper's numbers through the package, pass `p_treat = 0.5`
  explicitly.

## Running

From this directory, with R packages `medicaldata`, `tidyverse`, `MatchIt`,
`optmatch`, `foreach`, and `ggplot2` available:

```r
setwd("replication")
source("OPT_Analysis.R", encoding = "UTF-8")
```

`OPT_Analysis.R` loads the OPT data from `medicaldata`, maps Yes/No items to
0/1, restricts to the 368 participants with complete baseline covariates, and
reproduces the naive, weighting, and double-robust estimates together with the
tipping-point analysis. Archived result tables are included as
`OPT_PS_Analysis_Results.csv` and `OPT_PS_Analysis_Results_CZ.csv`.

The other scripts (`OPT数据分析.r`, `OPT数据分析_CZ.R`, `PS_Functions_CZ.R`,
`verify_CZ.R`, and `diag_*.R`) are auxiliary implementations and diagnostic
checks retained unchanged for transparency.
