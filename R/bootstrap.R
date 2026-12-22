#' Bootstrap confidence intervals for the principal type effect
#'
#' Non-parametric bootstrap for the complier effect (\code{ITTc}), resampling
#' observations with replacement and recomputing the requested estimators on
#' each replicate. Percentile intervals are returned for the two
#' counterfactual means and for their difference.
#'
#' @param data A data frame as described in \code{\link{EstimateEffects}}.
#' @param covariate_names Character vector of covariate column names, passed
#'   through to \code{\link{EstimateEffects}}.
#' @param BootstrapN Integer. Number of bootstrap replicates. Defaults to 500.
#' @param confidence_level Numeric. Confidence level, default 0.95.
#' @param true_value Optional numeric. Value of the effect used to compute
#'   coverage in the returned summary; only relevant in simulation studies.
#'   When \code{NULL} the coverage column is filled with \code{NA}.
#' @param null_value Numeric. Null value used for the bootstrap p-value.
#'   Defaults to 0.
#' @param estimators Character vector. Estimators to bootstrap; any subset of
#'   \code{c("WeightingS", "DRest")}.
#' @param s_formula,y_formula,y_family,p_treat Passed through to
#'   \code{\link{EstimateEffects}} so that the bootstrap uses exactly the same
#'   working models and allocation probability as the point estimate.
#' @param verbose Logical. If \code{TRUE}, progress messages are printed.
#'
#' @return A data frame with one row per estimator and columns
#'   \code{type}, the percentile confidence bounds \code{CI_Y1c_lower},
#'   \code{CI_Y1c_upper}, \code{CI_Y0c_lower}, \code{CI_Y0c_upper},
#'   \code{CI_ITTc_lower} and \code{CI_ITTc_upper}, a two-sided bootstrap
#'   \code{p_value} for \code{null_value}, and the indicators
#'   \code{CI_ITTc_cover} (the interval covers \code{true_value}),
#'   \code{CI_ITTc_includes_null} and \code{CI_ITTc_significant}.
#'
#' @seealso \code{\link{EstimateEffects}} for the analytic intervals.
#'
#' @examples
#' \dontrun{
#' set.seed(1)
#' dat <- GenerateData(
#'   SampleSize = 300,
#'   beta0 = 1, beta1 = 0.5, beta2 = 1, beta1_2 = 0.5,
#'   beta3 = c(0.2, -0.1, 0.3),
#'   beta_a = c(0.1, 0.1, 0.1), beta_c = c(0.2, 0.2, 0.2),
#'   beta_d = c(-0.1, -0.1, -0.1), beta_n = c(0, 0, 0)
#' )
#' ci <- CalculateBootstrapCI(dat, covariate_names = c("X1", "X2", "X3"),
#'                            BootstrapN = 200, true_value = 1.5)
#' }
#'
#' @export
CalculateBootstrapCI <- function(
  data,
  covariate_names,
  BootstrapN = 500,
  confidence_level = 0.95,
  true_value = NULL,
  null_value = 0,
  estimators = c("WeightingS", "DRest"),
  s_formula = NULL,
  y_formula = NULL,
  y_family = stats::gaussian(),
  p_treat = NULL,
  verbose = FALSE
){
  if (missing(covariate_names) || is.null(covariate_names) ||
      length(covariate_names) == 0) {
    stop("'covariate_names' must be supplied; covariates are never inferred from the data")
  }
  SampleSize <- nrow(data)

  estimate_fn <- function(d) {
    EstimateEffects(d,
                    covariate_names = covariate_names,
                    estimators      = estimators,
                    s_formula       = s_formula,
                    y_formula       = y_formula,
                    y_family        = y_family,
                    p_treat         = p_treat)
  }

  # Pre-allocate the result list to avoid repeated memory allocation
  results_list <- vector("list", length = BootstrapN)
  valid_count <- 0

  # Run the bootstrap serially to avoid nested parallelism
  for (b in 1:BootstrapN) {
    tryCatch({
      # Resample by index to avoid copying the whole data frame
      bootstrap_indices <- sample(1:SampleSize, SampleSize, replace=TRUE)
      # Create the bootstrap sample only when it is needed
      result <- estimate_fn(data[bootstrap_indices, ])
      if (nrow(result) > 0) {
        valid_count <- valid_count + 1
        results_list[[valid_count]] <- result
      }
    }, error = function(e) {
      # Skip problematic replicates instead of storing empty results
    })
    if (verbose && b %% max(1, floor(BootstrapN / 10)) == 0) {
      cat(sprintf("  bootstrap %d/%d\r", b, BootstrapN))
    }
  }

  # Keep only the valid replicates
  if (valid_count > 0) {
    results_list <- results_list[1:valid_count]
    # Combine the replicates in one go with do.call(rbind, ...)
    BootstrapResults <- do.call(rbind, results_list)
    rm(results_list)   # release the replicate list
    gc(FALSE)
  } else {
    # Return an empty data frame when no replicate succeeded
    return(data.frame(
      type = character(),
      CI_Y1c_lower = numeric(),
      CI_Y1c_upper = numeric(),
      CI_Y0c_lower = numeric(),
      CI_Y0c_upper = numeric(),
      CI_ITTc_lower = numeric(),
      CI_ITTc_upper = numeric(),
      p_value       = numeric(),
      CI_ITTc_cover = logical(),
      CI_ITTc_includes_null = logical(),
      CI_ITTc_significant = logical(),
      stringsAsFactors = FALSE
    ))
  }

  # Compute the percentile intervals
  CalculateCI <- function(estimates){
    alpha <- 1 - confidence_level
    lower <- quantile(estimates, alpha/2, na.rm=TRUE)
    upper <- quantile(estimates, 1 - alpha/2, na.rm=TRUE)
    return(c(lower=lower, upper=upper))
  }

  # Compute the intervals for each estimator and each quantity
  CI_Results <- BootstrapResults %>%
    group_by(type) %>%
    summarise(
      CI_Y1c_lower = CalculateCI(estY1c)[1],
      CI_Y1c_upper = CalculateCI(estY1c)[2],
      CI_Y0c_lower = CalculateCI(estY0c)[1],
      CI_Y0c_upper = CalculateCI(estY0c)[2],
      CI_ITTc_lower = CalculateCI(estITTc)[1],
      CI_ITTc_upper = CalculateCI(estITTc)[2],
      p_value = pmin(1, 2 * pmin(
        mean(estITTc <= null_value, na.rm = TRUE),
        mean(estITTc >= null_value, na.rm = TRUE)
      )),
      .groups='drop'
    ) %>%
    # Indicators for coverage and significance
    mutate(
      # Whether the interval covers null_value; if it does not, the effect is significant
      CI_ITTc_includes_null = (CI_ITTc_lower <= null_value) & (CI_ITTc_upper >= null_value),
      CI_ITTc_significant = !CI_ITTc_includes_null
    )

  if (is.null(true_value)) {
    CI_Results$CI_ITTc_cover <- NA
  } else {
    CI_Results$CI_ITTc_cover <-
      (CI_Results$CI_ITTc_lower <= true_value) & (CI_Results$CI_ITTc_upper >= true_value)
  }

  rm(BootstrapResults)  # release the combined data frame
  gc(FALSE)

  return(CI_Results)
}
