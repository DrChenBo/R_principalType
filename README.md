# principalType

`principalType` implements whole-population principal type estimators for the
complier type, together with a tipping-point
sensitivity analysis for departures from principal ignorability.

The estimator targets the marginal counterfactual means $E[Y_{1c}]$ and
$E[Y_{0c}]$ directly. Consequently it requires **neither the exclusion
restriction nor monotonicity**: identification rests on principal ignorability
plus a cross-world independence condition, and the complier proportion is
treated as a bounded, not identified, quantity.

## Estimators

| Estimator | Identification | Notes |
| --- | --- | --- |
| `WeightingS` | Principal ignorability (weighting on a working model for the intermediate event) | Analytic Hájek sandwich variance |
| `DRest` | Doubly robust, efficient influence function | Requires both working models; the allocation probability $\Pr(Z=1)$ enters the influence function explicitly |

## Installation

```r
# install.packages("remotes")
remotes::install_local("principalType")
```

## Quick start

```r
library(principalType)

set.seed(1)
dat <- GenerateData(
  SampleSize = 500,
  beta0 = 1, beta1 = 0.5, beta2 = 1, beta1_2 = 0.5,
  beta3 = c(0.2, -0.1, 0.3),
  beta_a = c(0.1, 0.1, 0.1),
  beta_c = c(0.2, 0.2, 0.2),
  beta_d = c(-0.1, -0.1, -0.1),
  beta_n = c(0, 0, 0)
)

## Point estimates with analytic confidence intervals
res <- EstimateEffects(
  dat,
  covariate_names = c("X1", "X2", "X3"),
  estimators = c("WeightingS", "DRest")
)
res$estITTc
res$CI_ITTc_lower
res$CI_ITTc_upper

## Bootstrap intervals
ci <- CalculateBootstrapCI(
  dat, covariate_names = c("X1", "X2", "X3"),
  BootstrapN = 500, true_value = 1.5,
  estimators = c("WeightingS", "DRest")
)

## Sensitivity to departures from principal ignorability
tp <- TippingPointAnalysis(
  dat, covariate_names = c("X1", "X2", "X3"),
  c_prop = 0.3,
  delta1_range = seq(-2, 2, by = 0.5),
  delta0_range = seq(-2, 2, by = 0.5),
  estimator_type = c("WeightingS", "DRest")
)
PlotTippingPoint(tp, select_type = "DRest")
```

## What the working models can be

`EstimateEffects` never guesses the covariate set: `covariate_names` is a
required argument, so the same set can be reused across data sets without
silently picking up columns such as the latent type `U`.

Four further arguments cover the cases that the fixed defaults would
otherwise mishandle:

- `s_formula` — replace the default `S ~ TrtA * (covariates)` with any logistic
  specification, for example `S ~ TrtA + X1 + X2`.
- `y_formula` — replace the default `Y ~ TrtA + S + TrtA:S + (covariates)` with
  any outcome specification, for example one containing splines or a
  covariate-by-`S` interaction.
- `y_family` — the outcome model is fitted by `glm`, so a binary or count
  outcome can be declared with `binomial()` or `poisson()` instead of the
  default `gaussian()`.
- `p_treat` — the probability of assignment to the treated arm. It defaults to
  the observed allocation proportion `mean(data$TrtA)`; supply the design value
  when the realised allocation departs from it, or when the trial is not 1:1.

## Note on the sensitivity analysis

`delta1` is the difference in potential outcomes under treatment between
always-takers and compliers, $E[Y_{1a}] - E[Y_{1c}]$; `delta0` is the analogous
difference under control between never-takers and compliers,
$E[Y_{0n}] - E[Y_{0c}]$. Both are zero when principal ignorability holds, and
the tipping-point region reports the combinations under which the estimated
complier effect remains significantly different from the null.

Because the complier proportion is not identified without monotonicity, it is a
separate sensitivity dimension rather than a fixed input. `c_prop` is checked
against the feasible range implied by the observed margins,

$$\max\{0,\ \Pr(S=1\mid Z=1) + \Pr(S=0\mid Z=0) - 1\} \le \pi_c \le \min\{\Pr(S=1\mid Z=1),\ \Pr(S=0\mid Z=0)\},$$

and values outside it are dropped with a warning, since they would imply a
negative probability for some principal type.

## Replication code

The original analysis code of the accompanying manuscript is archived verbatim
in `replication/` (see `replication/README.md`): the data-generating process and
both estimator implementations, the tipping-point sensitivity analysis, the OPT
data analysis, the simulation studies (including the 10,000-replicate driver),
and cross-checks against this package.
These scripts use their own `source()`-based function libraries rather than the
installed `principalType` package; cross-checks confirm that the two
implementations agree numerically when `p_treat = 0.5` is used.

## License

MIT.
