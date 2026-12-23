# 临时脚本：只检查 PStrata 在修正编码后的收敛性
library(medicaldata)
library(tidyverse)
library(PStrata)

data(opt)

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

cat("样本量:", nrow(opt_ps_data), "\n")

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
  chains = 2,
  iter = 1000,
  warmup = 500,
  cores = 1,
  seed = 2026,
  refresh = 50,
  verbose = TRUE,
  show_messages = TRUE,
  control = list(adapt_delta = 0.99, max_treedepth = 15)
)

cat("\n=== HMC 诊断 ===\n")
rstan::check_hmc_diagnostics(pstrata_fit$stanfit)

summ <- rstan::summary(pstrata_fit$stanfit)$summary
rhat <- summ[, "Rhat"]
ess_bulk <- summ[, "n_eff"]

cat("\n=== Rhat 最大值 ===\n")
print(max(rhat, na.rm = TRUE))
cat("=== Rhat > 1.01 参数个数 ===\n")
print(sum(rhat > 1.01, na.rm = TRUE))
cat("=== 最小有效样本量 ===\n")
print(min(ess_bulk, na.rm = TRUE))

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

cat("\n=== Complier 主层效应 ===\n")
cat("E[Y_{1c}] =", round(mean(y1c), 3), "\n")
cat("E[Y_{0c}] =", round(mean(y0c), 3), "\n")
cat("Effect =", round(mean(eff), 3), "\n")
cat("Posterior SD =", round(sd(eff), 3), "\n")
cat("95% CI = [", round(quantile(eff, .025), 3), ",", round(quantile(eff, .975), 3), "]\n")
