#' Simulate data from a principal type model
#'
#' Generates a data set from a four-principal-type model (always-taker,
#' complier, defier and never-taker) with a normally distributed outcome.
#' The type membership is drawn from a multinomial logistic model that depends
#' on three covariates, and the intermediate event is generated according to
#' the type and the randomised treatment.
#'
#' @param SampleSize Integer. Number of observations to generate.
#' @param beta0 Numeric. Intercept of the outcome model.
#' @param beta1 Numeric. Coefficient of the treatment indicator.
#' @param beta2 Numeric. Coefficient of the intermediate event indicator.
#' @param beta1_2 Numeric. Coefficient of the treatment by intermediate
#'   event interaction.
#' @param beta3 Numeric vector of length three. Coefficients of the
#'   covariates in the outcome model.
#' @param beta_a,beta_c,beta_d,beta_n Numeric vectors of length three.
#'   Coefficients of the multinomial logistic model for the probability of
#'   being an always-taker, complier, defier or never-taker, respectively.
#' @param d1 Numeric. Departure from principal ignorability in the treated arm:
#'   the difference in potential outcomes under treatment between always-takers
#'   and compliers, \eqn{E[Y_{1a}] - E[Y_{1c}]}. Defaults to 0, which restores
#'   the identifying assumption.
#' @param d0 Numeric. The analogous departure in the control arm,
#'   \eqn{E[Y_{0n}] - E[Y_{0c}]}. Defaults to 0.
#' @param p_treat Numeric in (0, 1). Probability of assignment to the treated
#'   arm. The realised allocation is balanced, that is
#'   \code{ceiling(SampleSize * p_treat)} observations are treated. Defaults to
#'   0.5.
#'
#' @return A data frame with columns \code{X1}, \code{X2}, \code{X3},
#'   \code{TrtA} (treatment, 0/1), \code{U} (principal type),
#'   \code{S} (intermediate event, 0/1) and \code{Y} (outcome). \code{U} is the
#'   latent type and is returned for simulation diagnostics only; it must never
#'   be used as a covariate in estimation.
#'
#' @examples
#' set.seed(1)
#' dat <- GenerateData(
#'   SampleSize = 200,
#'   beta0 = 1, beta1 = 0.5, beta2 = 1, beta1_2 = 0.5,
#'   beta3 = c(0.2, -0.1, 0.3),
#'   beta_a = c(0.1, 0.1, 0.1),
#'   beta_c = c(0.2, 0.2, 0.2),
#'   beta_d = c(-0.1, -0.1, -0.1),
#'   beta_n = c(0.0, 0.0, 0.0)
#' )
#' table(dat$U)
#'
#' @export
GenerateData <- function(SampleSize, beta0, beta1, beta2, beta1_2, beta3,
                         beta_a, beta_c, beta_d, beta_n, d1 = 0, d0 = 0,
                         p_treat = 0.5){
  if (!is.numeric(p_treat) || length(p_treat) != 1L || is.na(p_treat) ||
      p_treat <= 0 || p_treat >= 1) {
    stop("'p_treat' must be a single number strictly between 0 and 1")
  }

  X1 <- rnorm(SampleSize, mean = 2, sd = 1)
  X2 <- rnorm(SampleSize, mean = -2, sd = 1)
  X3 <- rbinom(SampleSize, size = 1, prob = 0.75)
  X <- cbind(X1, X2, X3)

  linear_a <- X %*% beta_a
  linear_c <- X %*% beta_c
  linear_d <- X %*% beta_d
  linear_n <- X %*% beta_n

  exp_a <- exp(linear_a)
  exp_c <- exp(linear_c)
  exp_d <- exp(linear_d)
  exp_n <- exp(linear_n)
  sum_exp <- exp_a + exp_c + exp_d + exp_n

  prob_a <- exp_a / sum_exp
  prob_c <- exp_c / sum_exp
  prob_d <- exp_d / sum_exp
  prob_n <- exp_n / sum_exp

  # Vectorised multinomial draw: invert the cumulative probabilities with one
  # uniform per observation, which is equivalent to drawing row by row but far
  # faster for the sample sizes used in simulation studies.
  u_draw <- runif(SampleSize)
  cp_a <- prob_a
  cp_c <- cp_a + prob_c
  cp_d <- cp_c + prob_d
  U <- ifelse(u_draw < cp_a, "a",
              ifelse(u_draw < cp_c, "c",
                     ifelse(u_draw < cp_d, "d", "n")))

  # Balanced allocation; ceiling handles the treated share for odd sample sizes.
  n_treat <- ceiling(SampleSize * p_treat)
  Z <- sample(c(rep(1, n_treat), rep(0, SampleSize - n_treat)))

  S_Z <- ifelse(U == "a", 1,
                ifelse(U == "c", Z,
                       ifelse(U == "d", 1 - Z, 0)))

  epsilon <- rnorm(SampleSize, mean = 0, sd = 1)
  Y <- beta0 + beta1*Z + beta2*S_Z + beta1_2*Z*S_Z + X %*% beta3 + epsilon

  # Departures from principal ignorability: d1 is the gap between
  # always-takers and compliers under treatment, d0 the gap between
  # never-takers and compliers under control.
  Y <- Y + d1 * Z * (U == 'a') + d0 * (1 - Z) * (U == 'n')

  data.frame(
    X1 = X1,
    X2 = X2,
    X3 = X3,
    TrtA = as.numeric(Z),
    U = U,
    S = as.numeric(S_Z),
    Y = as.numeric(Y)
  )
}
