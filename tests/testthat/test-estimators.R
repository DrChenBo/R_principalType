test_that("EstimateEffects returns one row per requested estimator", {
  dat <- sim_data()
  res <- EstimateEffects(dat, covariate_names = cv,
                         estimators = c("WeightingS", "DRest"))
  expect_s3_class(res, "data.frame")
  expect_equal(nrow(res), 2)
  expect_setequal(res$type, c("WeightingS", "DRest"))
  expect_true(all(c("estY1c", "estY0c", "estITTc", "se_ITTc",
                    "CI_ITTc_lower", "CI_ITTc_upper", "p_value") %in% names(res)))
})

test_that("unrecognised estimators are rejected", {
  dat <- sim_data()
  expect_error(EstimateEffects(dat, covariate_names = cv,
                               estimators = "not-an-estimator"))
  expect_error(EstimateEffects(dat, covariate_names = cv,
                               estimators = "MatchImp"))
  expect_error(EstimateEffects(dat, covariate_names = cv,
                               estimators = "GLM model"))
})

test_that("covariate_names is required and validated", {
  dat <- sim_data()
  expect_error(EstimateEffects(dat), "covariate_names")
  expect_error(EstimateEffects(dat, covariate_names = character(0)),
               "covariate_names")
  expect_error(EstimateEffects(dat, covariate_names = "not_a_column"),
               "missing required columns")
})

test_that("the latent principal type cannot leak in as a covariate", {
  dat <- sim_data()
  # U is returned by GenerateData for diagnostics only. Using it as a covariate
  # would condition on the very quantity being estimated, so the column must be
  # absent from any valid covariate set.
  expect_true("U" %in% names(dat))
  res <- EstimateEffects(dat, covariate_names = cv, estimators = "WeightingS")
  expect_false("U" %in% names(res))
})

test_that("the doubly robust estimator agrees with weighting when models are correct", {
  dat <- sim_data(n = 2000, seed = 7)
  res <- EstimateEffects(dat, covariate_names = cv,
                         estimators = c("WeightingS", "DRest"))
  expect_equal(res$estITTc[res$type == "DRest"],
               res$estITTc[res$type == "WeightingS"],
               tolerance = 0.15)
})

test_that("both estimators recover the true complier effect", {
  dat <- sim_data(n = 4000, seed = 13)
  res <- EstimateEffects(dat, covariate_names = cv,
                         estimators = c("WeightingS", "DRest"))
  expect_equal(res$estITTc, rep(true_ittc, 2), tolerance = 0.25)
})

test_that("p_treat is validated", {
  dat <- sim_data()
  expect_error(EstimateEffects(dat, covariate_names = cv, p_treat = 0),
               "strictly between 0 and 1")
  expect_error(EstimateEffects(dat, covariate_names = cv, p_treat = 1),
               "strictly between 0 and 1")
  expect_error(EstimateEffects(dat, covariate_names = cv, p_treat = c(0.5, 0.5)),
               "strictly between 0 and 1")
  expect_error(EstimateEffects(dat, covariate_names = cv, p_treat = "half"),
               "strictly between 0 and 1")
})

test_that("p_treat defaults to the observed allocation proportion", {
  dat <- sim_data()
  r_default  <- EstimateEffects(dat, covariate_names = cv, estimators = "DRest")
  r_explicit <- EstimateEffects(dat, covariate_names = cv, estimators = "DRest",
                                p_treat = mean(dat$TrtA))
  expect_equal(r_default$estITTc, r_explicit$estITTc, tolerance = 1e-10)
})

test_that("p_treat enters the efficient influence function", {
  # The EIF correction term is identically zero when the outcome model is
  # correct, so p_treat can only bite under misspecification. Covariates with
  # large effects are generated and then deliberately omitted from the working
  # models, which makes the correction term non-zero. A hard-coded 0.5 would
  # make the two calls below identical.
  set.seed(31)
  dat <- GenerateData(
    SampleSize = 600,
    beta0 = 1, beta1 = 0.5, beta2 = 1, beta1_2 = 0.5,
    beta3 = c(2, 2, 2),
    beta_a = c(0.1, 0.1, 0.1),
    beta_c = c(0.2, 0.2, 0.2),
    beta_d = c(-0.1, -0.1, -0.1),
    beta_n = c(0, 0, 0),
    p_treat = 2/3
  )
  r_ok <- EstimateEffects(dat, covariate_names = "X1", estimators = "DRest",
                          p_treat = 2/3)
  r_wrong <- EstimateEffects(dat, covariate_names = "X1", estimators = "DRest",
                             p_treat = 0.5)
  expect_gt(abs(r_ok$estITTc - r_wrong$estITTc), 1e-6)
})

test_that("an unbalanced allocation is handled correctly", {
  dat <- sim_data(n = 4000, seed = 37, p_treat = 2/3)
  expect_equal(mean(dat$TrtA), 2/3, tolerance = 0.01)
  res <- EstimateEffects(dat, covariate_names = cv, estimators = "DRest",
                         p_treat = 2/3)
  expect_equal(res$estITTc, true_ittc, tolerance = 0.3)
})

test_that("a custom intermediate event formula is honoured", {
  dat <- sim_data()
  res <- EstimateEffects(dat, covariate_names = cv, estimators = "WeightingS",
                         s_formula = S ~ TrtA + X1 + X2 + X3)
  expect_s3_class(res, "data.frame")
  expect_true(is.finite(res$estITTc))
  expect_error(EstimateEffects(dat, covariate_names = cv, s_formula = Y ~ TrtA + X1),
               "response of 's_formula' must be 'S'")
})

test_that("a binomial outcome family is supported", {
  dat <- sim_data(n = 600, seed = 41)
  dat$Y <- as.numeric(dat$Y > stats::median(dat$Y))
  res <- EstimateEffects(dat, covariate_names = cv, estimators = "DRest",
                         y_family = stats::binomial())
  expect_s3_class(res, "data.frame")
  expect_true(is.finite(res$estITTc))
})

test_that("a departure from principal ignorability biases the estimate", {
  dat <- sim_data(n = 4000, seed = 43, d1 = 1.5)
  res <- EstimateEffects(dat, covariate_names = cv, estimators = "DRest")
  expect_gt(abs(res$estITTc[res$type == "DRest"] - true_ittc), 0.3)
})

test_that("a custom outcome formula is honoured", {
  dat <- sim_data(n = 600, seed = 45)
  full <- EstimateEffects(dat, covariate_names = cv, estimators = "DRest")
  reduced <- EstimateEffects(dat, covariate_names = cv, estimators = "DRest",
                             y_formula = Y ~ TrtA + S + TrtA:S + X1)
  # Dropping X2 and X3 from the outcome model must move the estimate.
  expect_gt(abs(full$estITTc - reduced$estITTc), 1e-6)
  expect_error(EstimateEffects(dat, covariate_names = cv,
                               y_formula = S ~ TrtA + X1),
               "response of 'y_formula' must be 'Y'")
})
