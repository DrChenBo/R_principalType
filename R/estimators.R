#' Estimate the whole-population principal type effect for the complier type
#'
#' Estimates the whole-population principal type effect
#' \eqn{\tau_c = E[Y_{1c}] - E[Y_{0c}]}, together with analytic (sandwich)
#' confidence intervals.
#'
#' The estimator targets the marginal counterfactual means \eqn{E[Y_{1c}]} and
#' \eqn{E[Y_{0c}]} directly, so it requires neither the exclusion restriction
#' nor monotonicity. Identification rests on principal ignorability and a
#' cross-world independence condition; the deviation of the two is what
#' \code{\link{TippingPointAnalysis}} probes.
#'
#' Two estimators are available:
#' \describe{
#'   \item{\code{"WeightingS"}}{Inverse-probability weighting of the
#'     intermediate event, using a working model for the principal scores
#'     \eqn{e_{1,1}(X)=\Pr(S_1=1|X)} and \eqn{e_{0,0}(X)=\Pr(S_0=0|X)}. The
#'     weights are normalised so that they average to one within the relevant
#'     subgroup.}
#'   \item{\code{"DRest"}}{Doubly robust estimation combining the outcome
#'     regression and the weighting model through the efficient influence
#'     function.}
#' }
#'
#' @param data A data frame containing at least the columns \code{TrtA}
#'   (treatment, 0/1), \code{S} (intermediate event, 0/1), \code{Y} (outcome)
#'   and the covariates named in \code{covariate_names}.
#' @param covariate_names Character vector of covariate column names used by
#'   both working models. The argument is required and is never inferred from
#'   the data, so that the same covariate set can be reused across data sets.
#' @param estimators Character vector. Any subset of
#'   \code{c("WeightingS", "DRest")}. The default is both.
#' @param s_formula Optional formula for the intermediate event model. The
#'   response must be \code{S}. Defaults to \code{S ~ TrtA * (covariates)},
#'   that is, a logistic model with a full set of treatment by covariate
#'   interactions.
#' @param y_formula Optional formula for the outcome model, used by
#'   \code{"DRest"} only. The response must be \code{Y}. Defaults to
#'   \code{Y ~ TrtA + S + TrtA:S + (covariates)}, that is, a main-effects
#'   model in the covariates plus a treatment by intermediate-event
#'   interaction. Supply your own formula when the outcome depends on the
#'   covariates non-linearly, or when the covariate effects should differ by
#'   intermediate-event status.
#' @param y_family A \code{\link[stats]{family}} for the outcome model, used
#'   by \code{"DRest"} only. Defaults to \code{gaussian()}; use
#'   \code{binomial()} for a binary outcome.
#' @param p_treat Optional single number strictly between 0 and 1 giving the
#'   probability of assignment to the treated arm, \eqn{\Pr(Z = 1)}, which
#'   enters the efficient influence function. Defaults to the observed
#'   allocation proportion \code{mean(data$TrtA)}. Supply the design value
#'   explicitly when the realised allocation departs from it.
#' @param confidence_level Numeric. Confidence level for the analytic normal
#'   intervals, default 0.95. Must be a single number strictly between 0 and 1.
#' @param verbose Logical. If \code{TRUE}, progress messages and model
#'   diagnostics are printed.
#'
#' @return A data frame with one row per estimator and columns \code{type},
#'   the counterfactual means \code{estY1c} and \code{estY0c} with their
#'   standard errors and confidence bounds, the complier effect
#'   \code{estITTc} with \code{se_ITTc}, \code{CI_ITTc_lower},
#'   \code{CI_ITTc_upper} and \code{p_value}. Columns that are not produced
#'   by a given estimator are filled with \code{NA}.
#'
#' @seealso \code{\link{CalculateBootstrapCI}} for bootstrap intervals and
#'   \code{\link{TippingPointAnalysis}} for a sensitivity analysis.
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
#' res <- EstimateEffects(dat, covariate_names = c("X1", "X2", "X3"))
#' }
#'
#' @export
EstimateEffects <- function(data,
                            covariate_names,
                            estimators = c("WeightingS", "DRest"),
                            s_formula = NULL,
                            y_formula = NULL,
                            y_family = stats::gaussian(),
                            p_treat = NULL,
                            confidence_level = 0.95,
                            verbose = FALSE) {

  ## ---- argument checks -------------------------------------------------
  if (missing(covariate_names) || is.null(covariate_names) ||
      length(covariate_names) == 0) {
    stop("'covariate_names' must be supplied; covariates are never inferred from the data")
  }
  if (!is.character(covariate_names)) {
    stop("'covariate_names' must be a character vector of column names")
  }
  available_estimators <- c("WeightingS", "DRest")
  if (length(estimators) == 0) {
    stop("'estimators' must contain at least one estimator type")
  }
  if (!all(estimators %in% available_estimators)) {
    invalid <- estimators[!estimators %in% available_estimators]
    stop(sprintf("Unrecognised estimator type: %s", paste(invalid, collapse = ", ")))
  }
  estimators <- unique(estimators)

  required_cols <- c("TrtA", "S", "Y", covariate_names)
  missing_cols <- setdiff(required_cols, names(data))
  if (length(missing_cols) > 0) {
    stop(sprintf("Data is missing required columns: %s", paste(missing_cols, collapse = ", ")))
  }

  data$S <- as.numeric(data$S)
  data$TrtA <- as.numeric(data$TrtA)
  if (any(is.na(data$S)) || any(is.na(data$TrtA))) {
    stop("S and TrtA must not contain missing values")
  }
  if (!all(data$S %in% c(0, 1))) {
    stop("S must be a binary variable")
  }
  if (!all(data$TrtA %in% c(0, 1))) {
    stop("TrtA must be a binary variable")
  }

  ## ---- allocation probability Pr(Z = 1) --------------------------------
  if (is.null(p_treat)) {
    p_treat_hat <- mean(data$TrtA)
  } else {
    if (!is.numeric(p_treat) || length(p_treat) != 1L || is.na(p_treat) ||
        p_treat <= 0 || p_treat >= 1) {
      stop("'p_treat' must be a single number strictly between 0 and 1")
    }
    p_treat_hat <- p_treat
  }

  needs_s_model <- any(estimators %in% c("WeightingS", "DRest"))
  needs_y_model <- "DRest" %in% estimators

  cov_formula_str <- paste(covariate_names, collapse = " + ")

  ## ---- working model for the intermediate event ------------------------
  if (needs_s_model) {
    if (is.null(s_formula)) {
      s_formula <- as.formula(paste0("S ~ TrtA * (", cov_formula_str, ")"))
    } else {
      if (!inherits(s_formula, "formula")) {
        stop("'s_formula' must be a formula")
      }
      if (!identical(deparse(s_formula[[2]]), "S")) {
        stop("the response of 's_formula' must be 'S'")
      }
    }
    if (verbose) cat("\n[info] Fitting the intermediate event model (S model)...\n")
    if (verbose) cat("[info] Model formula:", deparse(s_formula), "\n")

    SxGfit_model <- suppressWarnings(
      tryCatch(
        glm(s_formula, family = binomial(link = 'logit'), data = data),
        error = function(e) {
          simple_s_formula <- as.formula(paste0("S ~ TrtA + ", cov_formula_str))
          if (verbose) cat("[warning] Model fitting failed; using the simpler model:\n")
          if (verbose) cat("[info] Simpler model formula:", deparse(simple_s_formula), "\n")
          glm(simple_s_formula, family = binomial(link = 'logit'), data = data)
        }
      )
    )

    if (verbose) {
      na_coefs <- names(coef(SxGfit_model))[is.na(coef(SxGfit_model))]
      if (length(na_coefs) > 0) {
        cat("[warning] Coefficients set to NA due to collinearity in the S model:\n")
        cat("  ", paste(na_coefs, collapse = ", "), "\n")
      } else {
        cat("[info] All S model coefficients are estimable\n")
      }
    }

    predic_S1c <- mutate(data, TrtA = 1)
    predic_S0c <- mutate(data, TrtA = 0)
    PoS1 <- mean(data$S[data$TrtA == 1])
    PoS0 <- 1 - mean(data$S[data$TrtA == 0])

    data <- suppressWarnings(
      mutate(
        data,
        Pred_Sx1 = predict(SxGfit_model, type = 'response', newdata = predic_S1c),
        Pred_Sx0 = 1 - predict(SxGfit_model, type = 'response', newdata = predic_S0c),
        # Guard against infinite weights from extreme probabilities
        Pred_Sx1 = pmax(pmin(Pred_Sx1, 0.999), 0.001),
        Pred_Sx0 = pmax(pmin(Pred_Sx0, 0.999), 0.001),
        WeightS = case_when(
          TrtA == 1 & S == 1 ~ PoS1 / Pred_Sx1,
          TrtA == 0 & S == 0 ~ PoS0 / Pred_Sx0
        )
      )
    )
    if (verbose) cat("[info] S model fitted\n")
  }

  ## ---- outcome model ---------------------------------------------------
  if (needs_y_model) {
    if (verbose) cat("\n[info] Fitting the outcome model (Y model)...\n")
    if (is.null(y_formula)) {
      y_formula <- as.formula(paste0("Y ~ TrtA + S + TrtA:S + ", cov_formula_str))
    } else {
      if (!inherits(y_formula, "formula")) {
        stop("'y_formula' must be a formula")
      }
      if (!identical(deparse(y_formula[[2]]), "Y")) {
        stop("the response of 'y_formula' must be 'Y'")
      }
    }
    if (verbose) cat("[info] Model formula:", deparse(y_formula), "\n")

    Y_model_fit <- glm(y_formula, family = y_family, data = data)

    if (verbose) {
      na_coefs <- names(coefficients(Y_model_fit))[is.na(coefficients(Y_model_fit))]
      if (length(na_coefs) > 0) {
        cat("[warning] Coefficients set to NA due to collinearity in the Y model:\n")
        cat("  ", paste(na_coefs, collapse = ", "), "\n")
      } else {
        cat("[info] All Y model coefficients are estimable\n")
      }
    }

    predic_1c <- data %>% mutate(TrtA = 1, S = 1)
    predic_0c <- data %>% mutate(TrtA = 0, S = 0)

    data <- mutate(
      data,
      Y1c_pred = predict(Y_model_fit, newdata = predic_1c, type = 'response'),
      Y0c_pred = predict(Y_model_fit, newdata = predic_0c, type = 'response')
    )
    if (verbose) cat("[info] Y model fitted\n")

    if ('DRest' %in% estimators) {
      if (!needs_s_model) {
        stop("DRest requires the weighting model")
      }
      # Efficient influence function for E[Y_{1c}] and E[Y_{0c}]. The
      # denominator carries Pr(Z = z) explicitly, so a non-1:1 allocation is
      # handled correctly.
      data <- mutate(
        data,
        Y1c_DR = Y1c_pred + (TrtA == 1 & S == 1) / (Pred_Sx1 * p_treat_hat) * (Y - Y1c_pred),
        Y0c_DR = Y0c_pred + (TrtA == 0 & S == 0) / (Pred_Sx0 * (1 - p_treat_hat)) * (Y - Y0c_pred)
      )
    }
  }

  ## ---- assemble the results --------------------------------------------
  if (!is.numeric(confidence_level) || length(confidence_level) != 1 ||
      !is.finite(confidence_level) || confidence_level <= 0 || confidence_level >= 1) {
    stop("'confidence_level' must be a single number strictly between 0 and 1")
  }
  z_crit <- stats::qnorm(1 - (1 - confidence_level) / 2)

  build_row <- function(estimator) {
    switch(
      estimator,
      'WeightingS' = {
        if (!needs_s_model) stop("WeightingS has not been computed")
        # Horvitz-Thompson ratio (Hajek) estimator sum(Y * w) / sum(w)
        w1 <- data$WeightS[data$TrtA == 1 & data$S == 1]
        w0 <- data$WeightS[data$TrtA == 0 & data$S == 0]
        y1 <- data$Y[data$TrtA == 1 & data$S == 1]
        y0 <- data$Y[data$TrtA == 0 & data$S == 0]
        estY1c  <- sum(y1 * w1) / sum(w1)
        estY0c  <- sum(y0 * w0) / sum(w0)
        estITTc <- estY1c - estY0c
        # Hajek sandwich variance, treating the weights as fixed
        V_Y1c   <- sum(w1^2 * (y1 - estY1c)^2) / sum(w1)^2
        V_Y0c   <- sum(w0^2 * (y0 - estY0c)^2) / sum(w0)^2
        se_Y1c  <- sqrt(V_Y1c)
        se_Y0c  <- sqrt(V_Y0c)
        se_ITTc <- sqrt(V_Y1c + V_Y0c)
        z_stat  <- estITTc / se_ITTc
        tibble(
          type          = 'WeightingS',
          estY1c        = estY1c,
          se_Y1c        = se_Y1c,
          CI_Y1c_lower  = estY1c - z_crit * se_Y1c,
          CI_Y1c_upper  = estY1c + z_crit * se_Y1c,
          estY0c        = estY0c,
          se_Y0c        = se_Y0c,
          CI_Y0c_lower  = estY0c - z_crit * se_Y0c,
          CI_Y0c_upper  = estY0c + z_crit * se_Y0c,
          estITTc       = estITTc,
          se_ITTc       = se_ITTc,
          CI_ITTc_lower = estITTc - z_crit * se_ITTc,
          CI_ITTc_upper = estITTc + z_crit * se_ITTc,
          p_value       = 2 * pnorm(-abs(z_stat))
        )
      },
      'DRest' = {
        if (!needs_y_model || !needs_s_model) stop("DRest requires both the weighting and the outcome model")
        phi_1c  <- data$Y1c_DR
        phi_0c  <- data$Y0c_DR
        n       <- nrow(data)
        estY1c  <- mean(phi_1c)
        estY0c  <- mean(phi_0c)
        estITTc <- estY1c - estY0c
        # EIF sandwich variance with a Bessel correction; the ITTc variance uses
        # the joint influence function, so the two components cannot simply be added
        V_Y1c   <- sum((phi_1c - estY1c)^2) / (n * (n - 1))
        V_Y0c   <- sum((phi_0c - estY0c)^2) / (n * (n - 1))
        V_ITTc  <- sum(((phi_1c - estY1c) - (phi_0c - estY0c))^2) / (n * (n - 1))
        se_Y1c  <- sqrt(V_Y1c)
        se_Y0c  <- sqrt(V_Y0c)
        se_ITTc <- sqrt(V_ITTc)
        z_stat  <- estITTc / se_ITTc
        tibble(
          type          = 'DRest',
          estY1c        = estY1c,
          se_Y1c        = se_Y1c,
          CI_Y1c_lower  = estY1c - z_crit * se_Y1c,
          CI_Y1c_upper  = estY1c + z_crit * se_Y1c,
          estY0c        = estY0c,
          se_Y0c        = se_Y0c,
          CI_Y0c_lower  = estY0c - z_crit * se_Y0c,
          CI_Y0c_upper  = estY0c + z_crit * se_Y0c,
          estITTc       = estITTc,
          se_ITTc       = se_ITTc,
          CI_ITTc_lower = estITTc - z_crit * se_ITTc,
          CI_ITTc_upper = estITTc + z_crit * se_ITTc,
          p_value       = 2 * pnorm(-abs(z_stat))
        )
      }
    )
  }

  rows <- lapply(estimators, build_row)
  bind_rows(rows)
}
