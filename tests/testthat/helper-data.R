# Shared fixtures for the test suite.

cv <- c("X1", "X2", "X3")

sim_data <- function(n = 300, seed = 1, p_treat = 0.5, d1 = 0, d0 = 0) {
  set.seed(seed)
  GenerateData(
    SampleSize = n,
    beta0 = 1, beta1 = 0.5, beta2 = 1, beta1_2 = 0.5,
    beta3 = c(0.2, -0.1, 0.3),
    beta_a = c(0.1, 0.1, 0.1),
    beta_c = c(0.2, 0.2, 0.2),
    beta_d = c(-0.1, -0.1, -0.1),
    beta_n = c(0, 0, 0),
    d1 = d1, d0 = d0, p_treat = p_treat
  )
}

# Under the simulation model the complier effect is exactly
# beta1 + beta2 + beta1_2 = 2.0, because the covariate contribution
# E[X beta3] cancels between the two counterfactual means.
true_ittc <- 0.5 + 1 + 0.5
