test_that("GenerateData returns the expected structure", {
  set.seed(1)
  dat <- GenerateData(
    SampleSize = 200,
    beta0 = 1, beta1 = 0.5, beta2 = 1, beta1_2 = 0.5,
    beta3 = c(0.2, -0.1, 0.3),
    beta_a = c(0.1, 0.1, 0.1),
    beta_c = c(0.2, 0.2, 0.2),
    beta_d = c(-0.1, -0.1, -0.1),
    beta_n = c(0, 0, 0)
  )
  expect_s3_class(dat, "data.frame")
  expect_named(dat, c("X1", "X2", "X3", "TrtA", "U", "S", "Y"))
  expect_equal(nrow(dat), 200)
  expect_true(all(dat$TrtA %in% c(0, 1)))
  expect_true(all(dat$S %in% c(0, 1)))
  expect_setequal(unique(dat$U), c("a", "c", "d", "n"))
})

test_that("GenerateData handles odd sample sizes", {
  set.seed(2)
  dat <- GenerateData(
    SampleSize = 201,
    beta0 = 1, beta1 = 0.5, beta2 = 1, beta1_2 = 0.5,
    beta3 = c(0.2, -0.1, 0.3),
    beta_a = c(0.1, 0.1, 0.1),
    beta_c = c(0.2, 0.2, 0.2),
    beta_d = c(-0.1, -0.1, -0.1),
    beta_n = c(0, 0, 0)
  )
  expect_equal(nrow(dat), 201)
})
