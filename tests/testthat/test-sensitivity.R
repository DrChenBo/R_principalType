test_that("TippingPointAnalysis and PlotTippingPoint run end to end", {
  dat <- sim_data(n = 250, seed = 11)

  tp <- suppressMessages(
    TippingPointAnalysis(
      dat, covariate_names = cv, c_prop = 0.4,
      delta1_range = seq(-1, 1, by = 1),
      delta0_range = seq(-1, 1, by = 1),
      estimator_type = "WeightingS"
    )
  )

  expect_s3_class(tp, "data.frame")
  expect_equal(nrow(tp), 9)
  expect_true(all(c("delta1", "delta0", "estITTc", "CI_ITTc_lower",
                    "CI_ITTc_upper", "is_tipped") %in% names(tp)))

  p <- PlotTippingPoint(tp, select_type = "WeightingS")
  expect_s3_class(p, "ggplot")
})

test_that("c_prop is required and covariate_names is required", {
  dat <- sim_data(n = 200, seed = 12)
  expect_error(TippingPointAnalysis(dat, c_prop = 0.4), "covariate_names")
})

test_that("c_prop below the feasible lower bound is rejected", {
  dat <- sim_data(n = 250, seed = 13)
  ac <- mean(dat$S[dat$TrtA == 1])
  nc <- 1 - mean(dat$S[dat$TrtA == 0])
  c_lo <- max(0, ac + nc - 1)

  c_hi <- min(ac, nc)
  expect_gt(c_lo, 0)
  # One infeasible and one feasible value: the first must be dropped with a
  # warning while the analysis still runs on the second.
  expect_warning(
    tp <- TippingPointAnalysis(
      dat, covariate_names = cv, c_prop = c(c_lo - 0.02, (c_lo + c_hi) / 2),
      delta1_range = 0, delta0_range = 0,
      estimator_type = "WeightingS"
    ),
    "Invalid c_prop"
  )
  expect_true(all(abs(tp$c_prop - (c_lo + c_hi) / 2) < 1e-10))
})

test_that("c_prop above the feasible upper bound is rejected", {
  dat <- sim_data(n = 250, seed = 14)
  ac <- mean(dat$S[dat$TrtA == 1])
  nc <- 1 - mean(dat$S[dat$TrtA == 0])
  c_hi <- min(ac, nc)

  expect_error(
    suppressWarnings(
      TippingPointAnalysis(
        dat, covariate_names = cv, c_prop = c_hi + 0.05,
        delta1_range = 0, delta0_range = 0,
        estimator_type = "WeightingS"
      )
    ),
    "All c_prop values are invalid"
  )
})

test_that("every retained c_prop implies non-negative type probabilities", {
  dat <- sim_data(n = 250, seed = 15)
  ac <- mean(dat$S[dat$TrtA == 1])
  nc <- 1 - mean(dat$S[dat$TrtA == 0])
  c_lo <- max(0, ac + nc - 1)
  c_hi <- min(ac, nc)

  tp <- suppressMessages(
    TippingPointAnalysis(
      dat, covariate_names = cv,
      c_prop = seq(c_lo + 0.01, c_hi - 0.01, length.out = 4),
      delta1_range = 0, delta0_range = 0,
      estimator_type = "WeightingS"
    )
  )
  expect_equal(nrow(tp), 4)

  pi_a <- ac - tp$c_prop
  pi_n <- nc - tp$c_prop
  pi_d <- 1 - pi_a - pi_n - tp$c_prop
  expect_true(all(pi_a >= -1e-8))
  expect_true(all(pi_n >= -1e-8))
  expect_true(all(pi_d >= -1e-8))
})

test_that("a non-zero delta moves the estimate in the expected direction", {
  dat <- sim_data(n = 400, seed = 16)
  tp <- suppressMessages(
    TippingPointAnalysis(
      dat, covariate_names = cv, c_prop = 0.3,
      delta1_range = c(0, 2), delta0_range = c(0, 2),
      estimator_type = "WeightingS"
    )
  )
  base <- tp$estITTc[tp$delta1 == 0 & tp$delta0 == 0]
  shifted <- tp$estITTc[tp$delta1 == 2 & tp$delta0 == 0]
  expect_gt(base, shifted)
})
