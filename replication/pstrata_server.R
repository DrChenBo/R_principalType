# ============================================================================
# PStrata server version
# - auto-install missing packages
# - use 50% of available CPU cores (each chain gets 1 core)
# - show sampling progress
# ============================================================================

options(repos = c(CRAN = "https://cloud.r-project.org"))

need_pkgs <- c("medicaldata", "tidyverse", "PStrata", "rstan", "StanHeaders")
for (p in need_pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) {
    install.packages(p)
  }
}

library(medicaldata)
library(tidyverse)
library(PStrata)
library(rstan)

# Avoid recompiling unchanged Stan models
rstan_options(auto_write = TRUE)

# Use 50% of available cores for parallel chains
n_chains <- max(2, floor(parallel::detectCores() / 2))
cat("Using", n_chains, "chains / cores (50% of available cores)\n")

data(opt)

# ----------------------------------------------------------------------------
# Data preparation
# ----------------------------------------------------------------------------
opt2 <- filter(opt, EDC.necessary. != "   ") %>%
  mutate(Completed.EDC = str_trim(if_else(EDC.necessary. == "No ", "No", Completed.EDC)))

yes_no_to01 <- function(x) {
  x <- trimws(as.character(x))
  out <- rep(NA_real_, length(x))
  out[x == "Yes"] <- 1
  out[x == "No"] <- 0
  out
}

opt_ps_data <- opt2 %>%
  mutate(
    TrtA = as.numeric(Group == "T"),
    S = as.numeric(Completed.EDC == "Yes"),
    Y = V5.PD.avg,
    Birth.outcome = str_trim(Birth.outcome),
    Black = yes_no_to01(Black),
    Hisp = yes_no_to01(Hisp),
    Age = as.numeric(Age),
    BMI = as.numeric(BMI),
    BL.PD.avg = as.numeric(BL.PD.avg)
  ) %>%
  filter(Birth.outcome == "Live birth") %>%
  select(TrtA, S, Y, Black, Hisp, Age, BMI, BL.PD.avg) %>%
  na.omit()

cat("Sample size:", nrow(opt_ps_data), "\n")

# ----------------------------------------------------------------------------
# PStrata model
# ----------------------------------------------------------------------------
pstrata_covariate_names <- c("Black", "Hisp", "Age", "BMI", "BL.PD.avg")
pstrata_rhs <- paste(pstrata_covariate_names, collapse = " + ")
pstrata_s_formula <- as.formula(paste("Z + D ~", pstrata_rhs))
pstrata_y_formula <- as.formula(paste("Y ~", pstrata_rhs))

pstrata_data <- opt_ps_data %>%
  mutate(
    Z = TrtA,
    D = S
  ) %>%
  select(Z, D, Y, all_of(pstrata_covariate_names)) %>%
  as.data.frame()

set.seed(2026)

pstrata_model <- PStrata::PStrataModel(
  S.formula = pstrata_s_formula,
  Y.formula = pstrata_y_formula,
  Y.family = gaussian(),
  strata = c(n = "00", c = "01", a = "11"),
  ER = NULL
)

pstrata_fit <- PStrata::fit(
  pstrata_model,
  data = pstrata_data,
  chains = n_chains,
  iter = 2000,
  warmup = 1000,
  cores = n_chains,
  seed = 2026,
  refresh = 50,
  verbose = TRUE,
  show_messages = TRUE,
  control = list(adapt_delta = 0.99, max_treedepth = 15)
)

# Save fitted object so you do not need to rerun sampling
saveRDS(pstrata_fit, "pstrata_fit.rds")

# ----------------------------------------------------------------------------
# Convergence diagnostics
# ----------------------------------------------------------------------------
cat("\n=== HMC diagnostics ===\n")
rstan::check_hmc_diagnostics(pstrata_fit$stanfit)

summ <- rstan::summary(pstrata_fit$stanfit)$summary
rhat <- summ[, "Rhat"]
ess_bulk <- summ[, "n_eff"]

cat("\n=== Convergence summary ===\n")
cat("Max Rhat:", max(rhat, na.rm = TRUE), "\n")
cat("Number of parameters with Rhat > 1.01:", sum(rhat > 1.01, na.rm = TRUE), "\n")
cat("Minimum effective sample size:", min(ess_bulk, na.rm = TRUE), "\n")

# ----------------------------------------------------------------------------
# Complier effect
# ----------------------------------------------------------------------------
est <- PStrata::estimate(pstrata_fit)
arr <- est$outcome_array
s_names <- dimnames(arr)$S
z_names <- dimnames(arr)$Z
c_idx <- match("c", s_names)
z0_idx <- grep("=0$", z_names)[1]
z1_idx <- grep("=1$", z_names)[1]

y1c <- as.numeric(arr[c_idx, z1_idx, ])
y0c <- as.numeric(arr[c_idx, z0_idx, ])
eff <- y1c - y0c

cat("\n=== Complier stratum effect ===\n")
cat("E[Y_{1c}] =", round(mean(y1c), 3), "\n")
cat("E[Y_{0c}] =", round(mean(y0c), 3), "\n")
cat("Effect =", round(mean(eff), 3), "\n")
cat("Posterior SD =", round(sd(eff), 3), "\n")
cat("95% CI = [", round(quantile(eff, .025), 3), ",", round(quantile(eff, .975), 3), "]\n")
