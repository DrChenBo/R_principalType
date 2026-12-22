test_that("CalculateBootstrapCI returns one row per estimator", {
  dat <- sim_data(n = 200, seed = 3)
  ci <- CalculateBootstrapCI(dat, covariate_names = cv, BootstrapN = 30,
                             true_value = 1.5, estimators = "WeightingS")
  expect_s3_class(ci, "data.frame")
  expect_equal(ci$type, "WeightingS")
  expect_true(all(c("CI_ITTc_lower", "CI_ITTc_upper",
                    "CI_ITTc_significant") %in% names(ci)))
  expect_true(ci$CI_ITTc_lower <= ci$CI_ITTc_upper)
})

test_that("covariate_names is required", {
  dat <- sim_data(n = 100)
  expect_error(CalculateBootstrapCI(dat), "covariate_names")
})

test_that("the coverage column is NA when true_value is NULL", {
  dat <- sim_data(n = 150, seed = 5)
  ci <- CalculateBootstrapCI(dat, covariate_names = cv, BootstrapN = 20,
                             estimators = "WeightingS")
  expect_true(all(is.na(ci$CI_ITTc_cover)))
})

test_that("p_treat is passed through to the estimator", {
  dat <- sim_data(n = 200, seed = 9, p_treat = 2/3)
  ci <- CalculateBootstrapCI(dat, covariate_names = cv, BootstrapN = 10,
                             estimators = "DRest", p_treat = 2/3)
  expect_s3_class(ci, "data.frame")
  expect_equal(ci$type, "DRest")
})
