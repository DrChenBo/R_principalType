#' Tipping-point sensitivity analysis for principal ignorability
#'
#' Assesses how sensitive the estimated complier effect is to departures from
#' principal ignorability and from the cross-world independence condition. Two
#' shift parameters are used:
#' \itemize{
#'   \item \code{delta1}: the difference in potential outcomes under treatment
#'     between always-takers and compliers,
#'     \eqn{\delta_1 = E[Y_{1a}] - E[Y_{1c}]};
#'   \item \code{delta0}: the analogous difference under control between
#'     never-takers and compliers,
#'     \eqn{\delta_0 = E[Y_{0n}] - E[Y_{0c}]}.
#' }
#' Both are zero when the identifying assumptions hold, so the analysis reports
#' the magnitude of departure that would be needed to overturn the conclusion.
#'
#' Note that neither the exclusion restriction nor monotonicity is required.
#' Because the complier proportion is not identified without monotonicity, it
#' is treated as a separate sensitivity dimension through \code{c_prop}, which
#' is constrained to the feasible range implied by the observed margins.
#'
#' @param data A data frame as described in \code{\link{EstimateEffects}}.
#' @param covariate_names Character vector of covariate column names, passed
#'   through to \code{\link{EstimateEffects}}.
#' @param c_prop Numeric. Assumed proportion of compliers, or a vector of
#'   proportions to loop over. Without monotonicity this proportion is only
#'   bounded, not identified: values outside
#'   \eqn{[\max(0, \Pr(S=1|Z=1) + \Pr(S=0|Z=0) - 1),\ \min(\Pr(S=1|Z=1), \Pr(S=0|Z=0))]}
#'   are dropped with a warning because they would imply a negative probability
#'   for some principal type.
#' @param delta1_range Numeric vector. Grid of values for \eqn{\delta_1}.
#'   Choose the range on the scale of \code{Y}.
#' @param delta0_range Numeric vector. Grid of values for \eqn{\delta_0}.
#' @param null_value Numeric. Null value tested, default 0.
#' @param true_value Optional numeric. True effect used for coverage
#'   evaluation in simulation studies.
#' @param estimator_type Character vector. Estimators to use; defaults to
#'   \code{c("WeightingS", "DRest")}.
#' @param s_formula,y_formula,y_family,p_treat Passed through to
#'   \code{\link{EstimateEffects}} so that every grid point uses the same
#'   working models and allocation probability as the point estimate.
#' @param ci_method Character. \code{"Analytical"} (default) or
#'   \code{"Bootstrap"}.
#' @param BootstrapN Integer. Number of bootstrap replicates when
#'   \code{ci_method = "Bootstrap"}.
#' @param confidence_level Numeric. Confidence level, default 0.95.
#' @param parallel Logical. Use a parallel backend over grid points?
#' @param n_cores Integer. Number of cores when \code{parallel = TRUE};
#'   defaults to two fewer than the detected number of cores.
#' @param chunk_size Integer. Number of grid points processed per chunk;
#'   \code{NULL} means no chunking.
#' @param checkpoint_dir Optional directory for intermediate results. When
#'   \code{NULL} a temporary directory is used and cleaned up on exit.
#' @param verbose Logical. If \code{TRUE}, progress messages are printed.
#'
#' @return A data frame with one row per
#'   combination of estimator, complier proportion, \code{delta1} and
#'   \code{delta0}, containing the point estimate, confidence bounds,
#'   significance indicator and distance from the naive estimate. The
#'   attributes record the analysis settings.
#'
#' @seealso \code{\link{PlotTippingPoint}}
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
#' tp <- TippingPointAnalysis(dat, covariate_names = c("X1", "X2", "X3"),
#'                            c_prop = 0.4,
#'                            delta1_range = seq(-1, 1, by = 0.5),
#'                            delta0_range = seq(-1, 1, by = 0.5))
#' PlotTippingPoint(tp, select_type = "DRest")
#' }
#'
#' @export
TippingPointAnalysis <- function(
    data,
    covariate_names,
    c_prop,
    delta1_range     = seq(-3, 3, by = 0.5),
    delta0_range     = seq(-3, 3, by = 0.5),
    null_value       = 0,
    true_value       = NULL,
    estimator_type   = c("WeightingS", "DRest"),
    s_formula        = NULL,
    y_formula        = NULL,
    y_family         = stats::gaussian(),
    p_treat          = NULL,
    ci_method        = "Analytical",   # "Analytical" or "Bootstrap"
    BootstrapN       = 500,
    confidence_level = 0.95,
    parallel         = FALSE,
    n_cores          = NULL,
    chunk_size       = NULL,   # grid points per chunk; NULL means no chunking
    checkpoint_dir   = NULL,   # directory for intermediate results; NULL uses a temporary directory
    verbose          = FALSE
) {
  if (missing(covariate_names) || is.null(covariate_names) ||
      length(covariate_names) == 0) {
    stop("'covariate_names' must be supplied; covariates are never inferred from the data")
  }
  ci_method <- match.arg(ci_method, c("Analytical", "Bootstrap"))

  estimate_fn <- function(d, ...) {
    EstimateEffects(d,
                    covariate_names  = covariate_names,
                    s_formula        = s_formula,
                    y_formula        = y_formula,
                    y_family         = y_family,
                    p_treat          = p_treat,
                    confidence_level = confidence_level,
                    ...)
  }
  bootstrap_fn <- function(d, ...) {
    CalculateBootstrapCI(d,
                         covariate_names = covariate_names,
                         s_formula       = s_formula,
                         y_formula       = y_formula,
                         y_family        = y_family,
                         p_treat         = p_treat,
                         ...)
  }

  # Step 1: observed margins, Pr(S = 1 | Z = 1) = pi_a + pi_c and
  # Pr(S = 0 | Z = 0) = pi_n + pi_c. Both identities hold whether or not
  # monotonicity is assumed.
  ac_hat <- mean(data$S[data$TrtA == 1])
  nc_hat <- 1 - mean(data$S[data$TrtA == 0])

  # Step 2: validate c_prop against the feasible range of pi_c. Without
  # monotonicity pi_d = 1 - ac_hat - nc_hat + pi_c must stay non-negative,
  # which gives the lower bound; the upper bound comes from pi_a, pi_n >= 0.
  c_lo <- max(0, ac_hat + nc_hat - 1)
  c_hi <- min(ac_hat, nc_hat)
  invalid_c <- c_prop[c_prop < c_lo | c_prop > c_hi]
  if (length(invalid_c) > 0) {
    warning(sprintf(
      paste0("Invalid c_prop values dropped. Without monotonicity the complier ",
             "proportion must lie in [%.4f, %.4f]; dropped: %s"),
      c_lo, c_hi, paste(signif(invalid_c, 4), collapse = ", ")
    ))
    c_prop <- c_prop[c_prop >= c_lo & c_prop <= c_hi]
  }
  if (length(c_prop) == 0) stop("All c_prop values are invalid; the analysis stops.")

  # Step 3: naive estimate and CI, for comparison
  tv <- if (!is.null(true_value)) true_value else null_value
  naive_full <- estimate_fn(data, estimators = estimator_type)
  naive_est <- naive_full %>%
    select(type, naive_Y1c = estY1c, naive_Y0c = estY0c, naive_ITTc = estITTc)

  if (ci_method == "Bootstrap") {
    # Bootstrap CI: resample the original data
    naive_ci <- bootstrap_fn(data, BootstrapN = BootstrapN,
                             confidence_level = confidence_level,
                             true_value = tv,
                             null_value = null_value,
                             estimators = estimator_type) %>%
      select(type, naive_CI_lower = CI_ITTc_lower, naive_CI_upper = CI_ITTc_upper)
  } else {
    # Analytical CI: taken directly from the estimate_fn output (Hajek/EIF sandwich)
    naive_ci <- naive_full %>%
      select(type, naive_CI_lower = CI_ITTc_lower, naive_CI_upper = CI_ITTc_upper)
  }

  # Step 4: build the full grid
  grid <- expand.grid(c_prop = c_prop, delta1 = delta1_range, delta0 = delta0_range,
                      stringsAsFactors = FALSE)
  total_runs <- nrow(grid)
  message(sprintf(
    "Tipping point analysis: %d grid points with %s CIs, %d EstimateEffects calls",
    total_runs,
    if (ci_method == "Bootstrap") sprintf("bootstrap (%d resamples)", BootstrapN) else "analytical (Hajek/EIF sandwich)",
    total_runs
  ))

  # Chunking settings
  use_chunks <- !is.null(chunk_size) && chunk_size < total_runs
  if (use_chunks) {
    chunk_list <- split(1:total_runs, ceiling((1:total_runs) / chunk_size))
    n_chunks <- length(chunk_list)
    tmp_dir <- if (!is.null(checkpoint_dir)) {
      dir.create(checkpoint_dir, showWarnings = FALSE, recursive = TRUE)
      checkpoint_dir
    } else {
      td <- file.path(tempdir(), paste0("tipping_", format(Sys.time(), "%Y%m%d%H%M%S")))
      dir.create(td, showWarnings = FALSE)
      td
    }
    message(sprintf(
      "Chunked mode: %d grid points in %d chunks (at most %d each); intermediate results saved to:\n  %s",
      total_runs, n_chunks, chunk_size, tmp_dir
    ))
  }

  # Single run: shift the individual outcomes, then estimate and get the CI
  run_one <- function(i) {
    cp <- grid$c_prop[i]
    d1 <- grid$delta1[i]
    d0 <- grid$delta0[i]

    # Share of always-takers inside {Z = 1, S = 1} and of never-takers inside
    # {Z = 0, S = 0}. Both are pure functions of the observed margins and the
    # assumed complier proportion, so no monotonicity is involved.
    a_over_ac <- (ac_hat - cp) / ac_hat   # a/(a+c)
    n_over_nc <- (nc_hat - cp) / nc_hat   # n/(n+c)

    # Shift the outcome at the individual level
    data_corrected <- data
    data_corrected$Y[data$TrtA == 1 & data$S == 1] <-
      data$Y[data$TrtA == 1 & data$S == 1] - a_over_ac * d1
    data_corrected$Y[data$TrtA == 0 & data$S == 0] <-
      data$Y[data$TrtA == 0 & data$S == 0] - n_over_nc * d0

    # Point estimate
    point_est <- estimate_fn(data_corrected, estimators = estimator_type)

    if (ci_method == "Bootstrap") {
      # Bootstrap CI: resample the shifted data
      ci_est <- bootstrap_fn(data_corrected,
                             BootstrapN = BootstrapN,
                             confidence_level = confidence_level,
                             true_value = tv,
                             null_value = null_value,
                             estimators = estimator_type)
      rm(data_corrected)
      # Replace the analytical CI with the bootstrap CI
      result <- point_est %>%
        select(-CI_ITTc_lower, -CI_ITTc_upper, -p_value) %>%
        left_join(ci_est %>% select(type, CI_ITTc_lower, CI_ITTc_upper, p_value),
                  by = "type") %>%
        mutate(c_prop = cp, delta1 = d1, delta0 = d0,
               ac_hat = ac_hat, nc_hat = nc_hat,
               a_over_ac = a_over_ac, n_over_nc = n_over_nc)
    } else {
      # Analytical CI is already contained in point_est
      rm(data_corrected)
      result <- point_est %>%
        mutate(c_prop = cp, delta1 = d1, delta0 = d0,
               ac_hat = ac_hat, nc_hat = nc_hat,
               a_over_ac = a_over_ac, n_over_nc = n_over_nc)
    }
    rm(point_est)
    result
  }

  # Helper for formatting elapsed time
  fmt_time <- function(secs) {
    h <- floor(secs / 3600)
    m <- floor((secs %% 3600) / 60)
    s <- round(secs %% 60)
    if (h > 0) sprintf("%dh %dm %ds", h, m, s)
    else if (m > 0) sprintf("%dm %ds", m, s)
    else sprintf("%ds", s)
  }

  # Step 5: run serially or in parallel, optionally in chunks to save memory

  global_start_time <- proc.time()[3]
  completed_runs <- 0

  # Capture the function environment for clusterExport
  fn_env <- environment()
  exported_vars <- c("EstimateEffects", "ac_hat", "nc_hat", "grid", "data",
                     "estimator_type", "covariate_names", "s_formula",
                     "y_formula", "y_family", "p_treat",
                     "null_value", "tv", "run_one", "estimate_fn",
                     "ci_method")
  if (ci_method == "Bootstrap") {
    exported_vars <- c(exported_vars, "bootstrap_fn", "BootstrapN",
                       "confidence_level", "CalculateBootstrapCI")
  }

  if (parallel) {
    cores_use <- if (is.null(n_cores)) max(1, detectCores(logical = FALSE) - 2) else n_cores
    message(sprintf("Running in parallel on %d cores...", cores_use))
  }

  # Pre-generate seeds for each chunk from a separate meta-seed with widely
  # spaced offsets, so that the L'Ecuyer-CMRG streams do not overlap
  n_offsets <- if (use_chunks) n_chunks else 1L
  saved_rng <- if (exists(".Random.seed", envir = .GlobalEnv)) .GlobalEnv$.Random.seed else NULL
  set.seed(2026L * 997L + 113L)  # meta-seed: distinct from the main seed but still reproducible
  chunk_seeds <- sort(sample.int(n = 2e8L, size = n_offsets, replace = FALSE))
  # Restore the main process RNG state immediately
  if (!is.null(saved_rng)) assign(".Random.seed", saved_rng, envir = .GlobalEnv) else {
    if (exists(".Random.seed", envir = .GlobalEnv)) rm(".Random.seed", envir = .GlobalEnv)
  }

  # Process a set of indices serially
  run_serial <- function(indices) {
    res_list <- vector("list", length(indices))
    for (j in seq_along(indices)) {
      i <- indices[j]
      res_list[[j]] <- run_one(i)
      gc(FALSE)
      completed_runs <<- completed_runs + 1
      elapsed <- proc.time()[3] - global_start_time
      remaining <- if (completed_runs < total_runs) elapsed / completed_runs * (total_runs - completed_runs) else 0
      pct <- round(completed_runs / total_runs * 100)
      cat(sprintf("\r  %3d%%  elapsed: %s  |  remaining: %s   ",
                  pct, fmt_time(elapsed), fmt_time(remaining)))
      flush.console()
    }
    df <- bind_rows(res_list)
    rm(res_list); gc(FALSE)
    df
  }

  # Process a set of indices in parallel; the cluster is created and destroyed
  # on each call so that the OS reclaims worker memory
  run_parallel <- function(indices, iseed) {
    cl <- makeCluster(cores_use)
    on.exit({ stopCluster(cl); gc() }, add = TRUE)  # Destroy the cluster on both normal and abnormal exit
    registerDoSNOW(cl)
    clusterSetRNGStream(cl, iseed = iseed)
    clusterExport(cl, exported_vars, envir = fn_env)

    progress_fn <- function(n_done) {
      g_done <- completed_runs + n_done
      elapsed <- proc.time()[3] - global_start_time
      remaining <- if (g_done < total_runs) elapsed / g_done * (total_runs - g_done) else 0
      pct <- round(g_done / total_runs * 100)
      cat(sprintf("\r  %3d%%  elapsed: %s  |  remaining: %s   ",
                  pct, fmt_time(elapsed), fmt_time(remaining)))
      flush.console()
    }
    result <- foreach(
      i = indices, .combine = rbind,
      .options.snow = list(progress = progress_fn),
      .packages = c("principalType")
    ) %dopar% {
      run_one(i)
    }
    completed_runs <<- completed_runs + length(indices)
    cat("\n")
    result
    # on.exit: stopCluster, after which the OS reclaims the worker memory
  }

  # Chunked or single-pass execution
  if (use_chunks) {
    chunk_files <- character(n_chunks)
    for (ci in seq_along(chunk_list)) {
      message(sprintf("\n[chunk %d/%d] grid points #%d to #%d (seed = %d)...",
                      ci, n_chunks,
                      min(chunk_list[[ci]]), max(chunk_list[[ci]]),
                      chunk_seeds[ci]))
      if (parallel) {
        chunk_df <- run_parallel(chunk_list[[ci]], iseed = chunk_seeds[ci])
        # When run_parallel returns, on.exit has already destroyed the cluster
      } else {
        chunk_df <- run_serial(chunk_list[[ci]])
      }
      chunk_file <- file.path(tmp_dir, sprintf("chunk_%04d.rds", ci))
      saveRDS(chunk_df, chunk_file)
      chunk_files[ci] <- chunk_file
      rm(chunk_df); gc()
      message(sprintf("  [chunk %d/%d] done, saved to %s; workers destroyed",
                      ci, n_chunks, chunk_file))
    }
    message("Combining the chunk results...")
    results <- bind_rows(lapply(chunk_files, readRDS))
    if (is.null(checkpoint_dir)) {
      file.remove(chunk_files)
    }
  } else {
    # No chunking: the cluster is created once and destroyed by on.exit
    if (parallel) {
      results <- run_parallel(1:total_runs, iseed = chunk_seeds[1])
    } else {
      results <- run_serial(1:total_runs)
      cat("\n")
    }
  }

  # Step 6: merge the naive results and flag tipping points
  results <- results %>%
    left_join(naive_est, by = "type") %>%
    left_join(naive_ci, by = "type") %>%
    mutate(
      # Whether the CI covers null_value, that is, the effect is no longer significant
      CI_includes_0 = (CI_ITTc_lower <= null_value) & (CI_ITTc_upper >= null_value),
      is_tipped = CI_includes_0
    )

  # Store the analysis settings as attributes for the plotting function
  attr(results, "CI_method") <- ci_method
  attr(results, "confidence_level") <- confidence_level
  attr(results, "true_value") <- tv
  if (ci_method == "Bootstrap") {
    attr(results, "BootstrapN") <- BootstrapN
  }

  return(results)
}

# ============================================================================


#' Plot a tipping-point sensitivity analysis
#'
#' Draws a heat map of the estimated complier effect over the grid of
#' departures from principal ignorability, with the significance boundary
#' highlighted, for one estimator and one complier proportion at a time.
#'
#' @param sensitivity_results A data frame returned by
#'   \code{\link{TippingPointAnalysis}}.
#' @param select_type Character. Estimator to display, for example
#'   \code{"DRest"} or \code{"WeightingS"}.
#' @param select_c_prop Optional numeric. Complier proportion to display; if
#'   \code{NULL} the first available value is used.
#' @param show_sig_boundary Logical. Highlight the boundary between
#'   significant and non-significant regions?
#' @param facet_var Optional character. Column used to facet the plot, either
#'   \code{"type"} or \code{"c_prop"}.
#'
#' @return A \code{ggplot} object.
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
#' tp <- TippingPointAnalysis(dat, covariate_names = c("X1", "X2", "X3"),
#'                            c_prop = 0.4,
#'                            delta1_range = seq(-1, 1, by = 0.5),
#'                            delta0_range = seq(-1, 1, by = 0.5))
#' PlotTippingPoint(tp, select_type = "DRest")
#' }
#'
#' @export
PlotTippingPoint <- function(
    sensitivity_results,
    select_type       = "DRest",
    select_c_prop     = NULL,
    show_sig_boundary = TRUE,
    facet_var         = NULL
) {
  # Read the attributes before dplyr drops them
  ci_method  <- attr(sensitivity_results, "CI_method")
  if (is.null(ci_method)) ci_method <- "Unknown"
  boot_n     <- attr(sensitivity_results, "BootstrapN")
  if (is.null(boot_n)) boot_n <- "-"
  ci_level   <- attr(sensitivity_results, "confidence_level")
  if (is.null(ci_level)) ci_level <- "-"
  true_val   <- attr(sensitivity_results, "true_value")

  plot_data <- sensitivity_results %>%
    filter(type %in% select_type)

  if (is.null(select_c_prop)) {
    select_c_prop <- sort(unique(plot_data$c_prop))[1]
  }
  plot_data <- filter(plot_data, c_prop %in% select_c_prop)

  naive_ITTc_val <- mean(plot_data$naive_ITTc, na.rm = TRUE)

  # Distance between the shifted ITTc and the naive estimate
  plot_data$dist_from_naive <- plot_data$estITTc - naive_ITTc_val

  # Continuous variable used for the significance boundary
  # When naive_ITTc > 0, significance is lost once CI_ITTc_lower crosses 0
  # When naive_ITTc < 0, significance is lost once CI_ITTc_upper crosses 0
  if (naive_ITTc_val >= 0) {
    plot_data$ci_boundary <- plot_data$CI_ITTc_lower
  } else {
    plot_data$ci_boundary <- plot_data$CI_ITTc_upper
  }

  p <- ggplot(plot_data, aes(x = delta1, y = delta0)) +
    # Heat map: deviation from the naive estimate (0 means no shift)
    geom_tile(aes(fill = dist_from_naive)) +
    scale_fill_gradient2(
      low      = "#2166ac",
      mid      = "#f0e442",
      high     = "#b2182b",
      midpoint = 0,
      name     = "Deviation from \n point estimate "
    ) +
    labs(
      x = expression(delta[1] == E*"["*Y[1*a]*"]" - E*"["*Y[1*c]*"]"),
      y = expression(delta[0] == E*"["*Y[0*n]*"]" - E*"["*Y[0*c]*"]")
    ) +
    theme_bw(base_size = 12)

  if (show_sig_boundary) {
    # Solid black line: significance boundary where the CI bound equals 0
    # Only drawn when the data span zero
    if (min(plot_data$ci_boundary, na.rm = TRUE) < 0 &&
        max(plot_data$ci_boundary, na.rm = TRUE) > 0) {
      p <- p + geom_contour(
        aes(z = ci_boundary),
        breaks    = 0,
        color     = "black",
        linetype  = "solid",
        linewidth = 0.8
      )
    }
  }
  # Dashed grey line: contour where the point estimate crosses zero
  # Only drawn when the data span zero
  if (min(plot_data$estITTc, na.rm = TRUE) < 0 &&
      max(plot_data$estITTc, na.rm = TRUE) > 0) {
    p <- p + geom_contour(
      aes(z = estITTc),
      breaks    = 0,
      color     = "grey30",
      linetype  = "dashed",
      linewidth = 0.6
    )
  }

  if (!is.null(facet_var)) {
    if (facet_var == "type") {
      p <- p + facet_wrap(~type)
    } else if (facet_var == "c_prop") {
      # Custom labeller with three decimals for c_prop
      c_prop_labeller <- function(value) {
        sprintf("c_prop: %.3f", as.numeric(value))
      }
      p <- p + facet_wrap(~c_prop, labeller = labeller(c_prop = c_prop_labeller))
    }
  }

  return(p)
}
