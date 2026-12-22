# Regression tests for two defects fixed in commit a547125:
#   1. confidence_level was silently ignored for analytical CIs, which were
#      hard-coded at 1.96 * se while the attribute still recorded the requested
#      level.
#   2. ci_method = "Bootstrap" failed with "Column `p_value` doesn't exist"
#      because CalculateBootstrapCI never returned that column.

test_that("confidence_level scales the analytical CI by the correct z quantile", {
  dat <- sim_data(n = 300, seed = 21)
  r95 <- EstimateEffects(dat, covariate_names = cv,
                         estimators = c("WeightingS", "DRest"),
                         confidence_level = 0.95)
  r90 <- EstimateEffects(dat, covariate_names = cv,
                         estimators = c("WeightingS", "DRest"),
                         confidence_level = 0.90)

  hw95 <- (r95$CI_ITTc_upper - r95$CI_ITTc_lower) / 2
  hw90 <- (r90$CI_ITTc_upper - r90$CI_ITTc_lower) / 2

  # A hard-coded 1.96 would give a ratio of exactly 1 here.
  expect_equal(hw90 / hw95, rep(qnorm(0.95) / qnorm(0.975), 2),
               tolerance = 1e-9)
  expect_lt(max(hw90 / hw95), 0.9)

  # The half-width must equal z * se for each estimator.
  expect_equal(hw95, qnorm(0.975) * r95$se_ITTc, tolerance = 1e-10)
  expect_equal(hw90, qnorm(0.95) * r90$se_ITTc, tolerance = 1e-10)

  # Only the interval moves: point estimates and standard errors are unaffected.
  expect_equal(r90$estITTc, r95$estITTc, tolerance = 1e-12)
  expect_equal(r90$se_ITTc, r95$se_ITTc, tolerance = 1e-12)

  # The interval stays centred on the point estimate.
  expect_equal((r95$CI_ITTc_upper + r95$CI_ITTc_lower) / 2,
               r95$estITTc, tolerance = 1e-10)
})

test_that("confidence_level defaults to 0.95", {
  dat <- sim_data(n = 300, seed = 22)
  r_default  <- EstimateEffects(dat, covariate_names = cv, estimators = "WeightingS")
  r_explicit <- EstimateEffects(dat, covariate_names = cv, estimators = "WeightingS",
                                confidence_level = 0.95)
  expect_equal(r_default$CI_ITTc_lower, r_explicit$CI_ITTc_lower, tolerance = 1e-12)
  expect_equal(r_default$CI_ITTc_upper, r_explicit$CI_ITTc_upper, tolerance = 1e-12)
})

test_that("confidence_level is validated", {
  dat <- sim_data(n = 100, seed = 23)
  bad_values <- list(0, 1, -0.1, 1.5, NA_real_, c(0.9, 0.95), "0.95")
  for (bad in bad_values) {
    expect_error(
      EstimateEffects(dat, covariate_names = cv, confidence_level = bad),
      "strictly between 0 and 1"
    )
  }
})

test_that("confidence_level reaches the CI computed inside TippingPointAnalysis", {
  dat <- sim_data(n = 250, seed = 24)
  run <- function(cl) {
    suppressMessages(
      TippingPointAnalysis(
        dat, covariate_names = cv, c_prop = 0.4,
        delta1_range = 0, delta0_range = 0,
        estimator_type = "WeightingS",
        confidence_level = cl
      )
    )
  }
  tp95 <- run(0.95)
  tp90 <- run(0.90)

  hw95 <- (tp95$CI_ITTc_upper - tp95$CI_ITTc_lower) / 2
  hw90 <- (tp90$CI_ITTc_upper - tp90$CI_ITTc_lower) / 2
  expect_equal(hw90 / hw95, qnorm(0.95) / qnorm(0.975), tolerance = 1e-9)

  # The recorded attribute must describe the interval that was actually built.
  expect_equal(attr(tp95, "confidence_level"), 0.95)
  expect_equal(attr(tp90, "confidence_level"), 0.90)
})

test_that("CalculateBootstrapCI returns a usable p_value column", {
  dat <- sim_data(n = 200, seed = 25)
  ci <- CalculateBootstrapCI(dat, covariate_names = cv, BootstrapN = 20,
                             estimators = c("WeightingS", "DRest"),
                             null_value = 0)
  expect_true("p_value" %in% names(ci))
  expect_false(anyNA(ci$p_value))
  expect_true(all(ci$p_value >= 0 & ci$p_value <= 1))
})

test_that("the bootstrap p_value responds to the null value", {
  dat <- sim_data(n = 200, seed = 26)
  ci_null0 <- CalculateBootstrapCI(dat, covariate_names = cv, BootstrapN = 20,
                                   estimators = "WeightingS", null_value = 0)
  ci_null2 <- CalculateBootstrapCI(dat, covariate_names = cv, BootstrapN = 20,
                                   estimators = "WeightingS", null_value = true_ittc)
  # The true complier effect is 2.0, so a null at 0 should be rejected far more
  # strongly than a null at the true value.
  expect_lt(ci_null0$p_value, ci_null2$p_value)
})

test_that("ci_method = 'Bootstrap' runs end to end", {
  dat <- sim_data(n = 200, seed = 27)
  tp <- suppressMessages(
    TippingPointAnalysis(
      dat, covariate_names = cv, c_prop = 0.4,
      delta1_range = 0, delta0_range = 0,
      estimator_type = "WeightingS",
      ci_method = "Bootstrap", BootstrapN = 20
    )
  )
  expect_s3_class(tp, "data.frame")
  expect_equal(nrow(tp), 1)
  expect_true(all(c("CI_ITTc_lower", "CI_ITTc_upper", "p_value") %in% names(tp)))
  expect_true(tp$CI_ITTc_lower <= tp$CI_ITTc_upper)
})

test_that("analytical and bootstrap intervals agree in magnitude", {
  dat <- sim_data(n = 400, seed = 28)
  base_args <- list(data = dat, covariate_names = cv, c_prop = 0.4,
                    delta1_range = 0, delta0_range = 0,
                    estimator_type = "WeightingS")
  tp_an <- suppressMessages(do.call(TippingPointAnalysis, base_args))
  tp_bo <- suppressMessages(do.call(TippingPointAnalysis,
                                    c(base_args, list(ci_method = "Bootstrap",
                                                      BootstrapN = 60))))
  hw_an <- (tp_an$CI_ITTc_upper - tp_an$CI_ITTc_lower) / 2
  hw_bo <- (tp_bo$CI_ITTc_upper - tp_bo$CI_ITTc_lower) / 2
  # Not identical by construction, but they must not differ by an order of
  # magnitude.
  expect_lt(abs(log(hw_bo / hw_an)), log(3))
})
