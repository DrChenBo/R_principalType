#' principalType: Principal Type Effects for Intercurrent Events
#'
#' Tools for estimating whole-population principal type effects for the
#' complier type when the intermediate event is binary and monotonicity may
#' not hold. The estimator targets the marginal
#' counterfactual means directly, so the exclusion restriction is not
#' required either. The package implements a weighting estimator and a doubly
#' robust estimator based on the efficient influence function, analytic and
#' bootstrap confidence intervals, and a tipping-point sensitivity analysis
#' for departures from principal ignorability.
#'
#' @section Main functions:
#' \describe{
#'   \item{\code{\link{GenerateData}}}{Simulate data from a principal type
#'     model.}
#'   \item{\code{\link{EstimateEffects}}}{Estimate the complier effect with
#'     one or more estimators and an explicit covariate set.}
#'   \item{\code{\link{CalculateBootstrapCI}}}{Bootstrap confidence intervals.}
#'   \item{\code{\link{TippingPointAnalysis}}}{Sensitivity to departures from
#'     principal ignorability, with the complier proportion treated as an
#'     additional sensitivity dimension.}
#'   \item{\code{\link{PlotTippingPoint}}}{Visualise the sensitivity analysis.}
#' }
#'
#' @author Chen Bo \email{chenbof@163.com}
#' @keywords internal
"_PACKAGE"

#' @importFrom stats as.formula binomial coef coefficients complete.cases glm
#'   lm na.omit pnorm predict qnorm quantile rbinom rnorm runif sd setNames var
#' @importFrom utils capture.output flush.console head tail
#' @importFrom magrittr %>%
#' @importFrom dplyr bind_rows case_when filter group_by if_else left_join
#'   mutate n select summarise
#' @importFrom tibble tibble
#' @importFrom ggplot2 aes facet_wrap geom_contour geom_tile ggplot
#'   labeller labs scale_fill_gradient2 theme_bw
#' @importFrom foreach foreach %dopar%
#' @importFrom doSNOW registerDoSNOW
#' @importFrom parallel clusterExport clusterSetRNGStream detectCores
#'   makeCluster stopCluster
NULL

utils::globalVariables(c(
  "S", "TrtA", "Y", "Z", "U",
  "Pred_Sx1", "Pred_Sx0", "Pred_S", "WeightS",
  "Y1c_DR", "Y0c_DR",
  "estY1c", "estY0c", "estITTc",
  "CI_ITTc_lower", "CI_ITTc_upper",
  "CI_Y1c_lower", "CI_Y1c_upper", "CI_Y0c_lower", "CI_Y0c_upper",
  "se_ITTc", "se_Y1c", "se_Y0c", "p_value",
  "c_prop", "delta1", "delta0", "type",
  "naive_ITTc", "dist_from_naive", "ci_boundary", "significant",
  "CI_ITTc_includes_null", "CI_includes_0",
  "Y1c_pred", "Y0c_pred", "i",
  "value", "variable", "n"
))
