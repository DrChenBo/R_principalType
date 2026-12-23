# =============================================================================
# OPT数据分析_CZ.R
# 在 OPT数据分析.r 基础上的修订版（原文件不改动）
#
# 修订要点：
#  1) 传统 principal stratification 部分：原 PStrata 设定 ER = NULL + 默认
#     flat 先验，导致 never-taker / always-taker 在反事实臂无观测、后验无界，
#     结果出现 -5.7e13 量级的估计。本版改为 ER = c("n","a") + 信息先验，
#     并加入 MCMC 收敛诊断（Rhat / n_eff / divergent transitions），
#     诊断不过关时只报告"不可识别"，不输出点估计。
#  2) 新增不依赖贝叶斯的传统实现：IV/Wald CACE + bootstrap，
#     同时报告弱工具诊断（ITT_D 的 CI、F 统计量、complier 比例）。
#  3) 保留 naive 与 principal type（WeightingS / DRest）部分。
#  4) 增加缺失数据模式报告（原脚本 na.omit 从 776 降到 368，需要交代）。
#
# 结论提示：本数据的 ITT_D ≈ 0.007（处理对 EDC 完成率几乎无影响），
# complier 主层占比不足 1%，传统 CACE 在识别上是弱工具问题，
# 任何点估计都不可靠，应作为"不可识别"报告，而不是给一个数值。
# =============================================================================

library(medicaldata)
library(tidyverse)
suppressPackageStartupMessages({
  if (requireNamespace("MatchIt", quietly = TRUE)) library(MatchIt)
  if (requireNamespace("optmatch", quietly = TRUE)) library(optmatch)
})

data(opt)

# 与主类型函数库一致；若 MatchIt/optmatch 未安装，MatchImp 不可用，
# 但 WeightingS / DRest 不受影响。
source("PS_Functions_CZ.R", encoding = "UTF-8")
cat("已加载 PS_Functions.R\n")

opt2 <- filter(opt, EDC.necessary. != "   ") %>%
  mutate(Completed.EDC = str_trim(if_else(EDC.necessary. == "No ", "No", Completed.EDC)))

# ---- 描述性统计 -------------------------------------------------------------
pocket_depth_summary <- opt2 %>%
  group_by(Group, Completed.EDC) %>%
  summarise(n = n(), mean = mean(V5.PD.avg, na.rm = TRUE), sd = sd(V5.PD.avg, na.rm = TRUE),
            median = median(V5.PD.avg, na.rm = TRUE), min = min(V5.PD.avg, na.rm = TRUE),
            max = max(V5.PD.avg, na.rm = TRUE), .groups = "drop")
print("=== 描述性统计 ===")
print(pocket_depth_summary)

# ---- 数据转换 ---------------------------------------------------------------
yes_no_to01 <- function(x) {
  x <- trimws(as.character(x))
  out <- rep(NA_real_, length(x))
  out[x == "Yes"] <- 1
  out[x == "No"] <- 0
  out
}

opt_ps_data_full <- opt2 %>%
  mutate(
    TrtA = as.numeric(Group == "T"),
    S = as.numeric(Completed.EDC == "Yes"),
    Y = V5.PD.avg,
    Birth.outcome = str_trim(Birth.outcome),
    Preg.ended...37.wk = str_trim(Preg.ended...37.wk),
    Use.Alc = yes_no_to01(Use.Alc), Drug.Add = yes_no_to01(Drug.Add),
    Black = yes_no_to01(Black), Nat.Am = yes_no_to01(Nat.Am),
    Asian = yes_no_to01(Asian), Hisp = yes_no_to01(Hisp),
    Age = as.numeric(Age), BMI = as.numeric(BMI),
    Any.live.ptb.sb.sp.ab.in.ab = yes_no_to01(Any.live.ptb.sb.sp.ab.in.ab),
    Gest.diab = yes_no_to01(Gest.diab), BL.PD.avg = as.numeric(BL.PD.avg)
  ) %>%
  filter(Birth.outcome == "Live birth") %>%
  select(TrtA, S, Y, Birth.outcome, Preg.ended...37.wk, Use.Alc, Drug.Add, Black, Nat.Am,
         Asian, Hisp, Age, BMI, Any.live.ptb.sb.sp.ab.in.ab, Gest.diab, BL.PD.avg)

cat("\n=== 缺失数据模式 ===\n")
cat("live-birth 子集行数:", nrow(opt_ps_data_full), "\n")
cat("Y 缺失:", sum(is.na(opt_ps_data_full$Y)),
    " 其中 S=0 有", sum(is.na(opt_ps_data_full$Y) & opt_ps_data_full$S == 0),
    " 例，S=1 有", sum(is.na(opt_ps_data_full$Y) & opt_ps_data_full$S == 1), " 例\n")
cat("S=0 组 Y 缺失比例:", round(mean(is.na(opt_ps_data_full$Y[opt_ps_data_full$S == 0])), 3), "\n")
cat("S=1 组 Y 缺失比例:", round(mean(is.na(opt_ps_data_full$Y[opt_ps_data_full$S == 1])), 3), "\n")

opt_ps_data <- opt_ps_data_full %>% na.omit()
cat("完整案例行数:", nrow(opt_ps_data), "（删除", nrow(opt_ps_data_full) - nrow(opt_ps_data), "行）\n")
cat("注意：完整案例会删除 S=0 中约一半的 Y 缺失者，可能引入选择偏倚。\n")

cov_vars <- opt_ps_data %>%
  select(Use.Alc, Drug.Add, Black, Nat.Am, Asian, Hisp, Age, BMI,
         Any.live.ptb.sb.sp.ab.in.ab, Gest.diab, BL.PD.avg) %>%
  summarise(across(everything(), ~var(., na.rm = TRUE)))
cat("\n=== 协变量方差检查 ===\n"); print(t(cov_vars))

cat("\n=== 数据验证 ===\n")
cat("总样本量:", nrow(opt_ps_data), "\n")
print(table(TrtA = opt_ps_data$TrtA, S = opt_ps_data$S))

# ---- Naive ------------------------------------------------------------------
cat("\n=== Naive Estimator ===\n")
naive_results <- opt_ps_data %>% group_by(TrtA, S) %>%
  summarise(mean_Y = mean(Y), n = n(), .groups = "drop")
print(naive_results)

naive_Y1c <- naive_results %>% filter(TrtA == 1, S == 1) %>% pull(mean_Y)
naive_Y0c <- naive_results %>% filter(TrtA == 0, S == 0) %>% pull(mean_Y)
naive_ITTc <- naive_Y1c - naive_Y0c

confidence_level <- 0.95
group_1c <- opt_ps_data %>% filter(TrtA == 1, S == 1)
group_0c <- opt_ps_data %>% filter(TrtA == 0, S == 0)
n_1c <- nrow(group_1c); n_0c <- nrow(group_0c)
var_1c <- var(group_1c$Y); var_0c <- var(group_0c$Y)
se_ITTc <- sqrt(var_1c / n_1c + var_0c / n_0c)
df_welch <- (var_1c / n_1c + var_0c / n_0c)^2 /
  ((var_1c / n_1c)^2 / (n_1c - 1) + (var_0c / n_0c)^2 / (n_0c - 1))
t_critical <- qt(1 - (1 - confidence_level) / 2, df = df_welch)
naive_CI_ITTc_lower <- naive_ITTc - t_critical * se_ITTc
naive_CI_ITTc_upper <- naive_ITTc + t_critical * se_ITTc
naive_CI_ITTc_significant <- !((naive_CI_ITTc_lower <= 0) & (naive_CI_ITTc_upper >= 0))
se_Y1c <- sqrt(var_1c / n_1c); se_Y0c <- sqrt(var_0c / n_0c)
t_critical_1c <- qt(1 - (1 - confidence_level) / 2, df = n_1c - 1)
t_critical_0c <- qt(1 - (1 - confidence_level) / 2, df = n_0c - 1)
naive_CI_Y1c_lower <- naive_Y1c - t_critical_1c * se_Y1c
naive_CI_Y1c_upper <- naive_Y1c + t_critical_1c * se_Y1c
naive_CI_Y0c_lower <- naive_Y0c - t_critical_0c * se_Y0c
naive_CI_Y0c_upper <- naive_Y0c + t_critical_0c * se_Y0c

cat("\nNaive估计:\n")
cat("  Y_{1c}:", round(naive_Y1c, 2), " 95% CI [", round(naive_CI_Y1c_lower, 2), ",", round(naive_CI_Y1c_upper, 2), "]\n")
cat("  Y_{0c}:", round(naive_Y0c, 2), " 95% CI [", round(naive_CI_Y0c_lower, 2), ",", round(naive_CI_Y0c_upper, 2), "]\n")
cat("  Naive 差异:", round(naive_ITTc, 2), " 95% CI [", round(naive_CI_ITTc_lower, 2), ",", round(naive_CI_ITTc_upper, 2), "]\n")

covariate_names <- c("Use.Alc", "Drug.Add", "Black", "Nat.Am", "Asian", "Hisp",
                     "Age", "BMI", "BL.PD.avg")

# =============================================================================
# 传统 PS 实现 A：IV / Wald CACE（单调性 + 排除限制）
# =============================================================================
cat("\n=== 传统 PS-A：IV/Wald CACE（单调性 + ER）===\n")

n_obs <- nrow(opt_ps_data)
itt_y <- with(opt_ps_data, mean(Y[TrtA == 1]) - mean(Y[TrtA == 0]))
itt_d <- with(opt_ps_data, mean(S[TrtA == 1]) - mean(S[TrtA == 0]))
cace_iv <- itt_y / itt_d

# ITT_D 的 Wald 区间（两比例差）
p1 <- with(opt_ps_data, mean(S[TrtA == 1])); p0 <- with(opt_ps_data, mean(S[TrtA == 0]))
n1 <- sum(opt_ps_data$TrtA == 1); n0 <- sum(opt_ps_data$TrtA == 0)
se_itt_d <- sqrt(p1 * (1 - p1) / n1 + p0 * (1 - p0) / n0)
z_crit <- qnorm(1 - (1 - confidence_level) / 2)
itt_d_ci <- c(itt_d - z_crit * se_itt_d, itt_d + z_crit * se_itt_d)
f_weak <- (itt_d / se_itt_d)^2

cat("ITT_Y =", round(itt_y, 4), " ITT_D =", round(itt_d, 4),
    " 95% CI [", round(itt_d_ci[1], 4), ",", round(itt_d_ci[2], 4), "]\n")
cat("complier 比例（= ITT_D 的矩估计）:", round(itt_d * 100, 2), "%\n")
cat("弱工具 F =", round(f_weak, 3), "（<10 提示弱工具）\n")
cat("Wald CACE 点估计 =", round(cace_iv, 3), "（分母接近 0，不可解释）\n")

# bootstrap：同时保留 CACE 与 ITT_D 的抽样分布
set.seed(2026)
B <- 2000
boot_mat <- matrix(NA_real_, B, 2, dimnames = list(NULL, c("itt_d", "cace")))
for (b in seq_len(B)) {
  idx <- sample.int(n_obs, n_obs, replace = TRUE)
  db <- opt_ps_data[idx, ]
  num <- mean(db$Y[db$TrtA == 1]) - mean(db$Y[db$TrtA == 0])
  den <- mean(db$S[db$TrtA == 1]) - mean(db$S[db$TrtA == 0])
  boot_mat[b, "itt_d"] <- den
  boot_mat[b, "cace"] <- if (abs(den) > 1e-8) num / den else NA_real_
}
boot_itt_d_ci <- quantile(boot_mat[, "itt_d"], c(0.025, 0.975), na.rm = TRUE)
boot_cace_finite <- boot_mat[is.finite(boot_mat[, "cace"]), "cace"]
cat("bootstrap ITT_D 95% CI: [", round(boot_itt_d_ci[1], 4), ",", round(boot_itt_d_ci[2], 4), "]\n")
cat("bootstrap 中 ITT_D <= 0 的比例:", round(mean(boot_mat[, "itt_d"] <= 0), 3), "\n")
cat("bootstrap CACE 有限值比例:", round(length(boot_cace_finite) / B, 3), "\n")
if (length(boot_cace_finite) > 10) {
  cat("bootstrap CACE 2.5%/50%/97.5% 分位:",
      paste(round(quantile(boot_cace_finite, c(0.025, 0.5, 0.975)), 2), collapse = " / "), "\n")
}

# 结论标记：ITT_D 的 95% CI 跨 0 或 F < 10 时，CACE 不可识别
iv_identified <- !(itt_d_ci[1] <= 0 & itt_d_ci[2] >= 0) && f_weak >= 10
iv_note <- if (iv_identified) {
  "ITT_D 显著且 F>=10，CACE 可识别。"
} else {
  paste0("弱工具：ITT_D 的 95% CI [", round(itt_d_ci[1], 4), ", ", round(itt_d_ci[2], 4),
         "] 跨 0，complier 比例仅 ", round(itt_d * 100, 2),
         "%，CACE 不可识别；Wald 点估计及 bootstrap 分位数均不应作为效应估计报告。")
}
cat("判定:", iv_note, "\n")

iv_results <- tibble(
  type = "IV/Wald CACE (monotonicity + ER)",
  estY1c = NA_real_, estY0c = NA_real_,
  estITTc = if (iv_identified) cace_iv else NA_real_,
  CI_Y1c_lower = NA_real_, CI_Y1c_upper = NA_real_,
  CI_Y0c_lower = NA_real_, CI_Y0c_upper = NA_real_,
  CI_ITTc_lower = if (iv_identified) quantile(boot_cace_finite, 0.025, na.rm = TRUE) else NA_real_,
  CI_ITTc_upper = if (iv_identified) quantile(boot_cace_finite, 0.975, na.rm = TRUE) else NA_real_,
  CI_ITTc_includes_zero = NA,
  CI_ITTc_significant = NA,
  se_ITTc = if (iv_identified) sd(boot_cace_finite, na.rm = TRUE) else NA_real_,
  p_value = NA_real_,
  outcome = "Whole-mouth average pocket depth at visit 5 (V5.PD.avg, mm)",
  estimand = "Classical principal stratum effect: E[Y_1-Y_0|V=c] (Wald/IV)",
  remark = paste0(
    "单调性 + 排除限制下的传统 CACE，Wald 比 = ITT_Y/ITT_D；bootstrap 2000 次。",
    "ITT_Y = ", round(itt_y, 4), "，ITT_D = ", round(itt_d, 4),
    "（95% CI [", round(itt_d_ci[1], 4), ", ", round(itt_d_ci[2], 4), "]），F = ", round(f_weak, 3), "。",
    iv_note)
)

# =============================================================================
# 传统 PS 实现 B：PStrata 修正版（ER = c("n","a") + 信息先验 + 收敛诊断）
# =============================================================================
cat("\n=== 传统 PS-B：PStrata 修正版 ===\n")

pstrata_covariate_names <- c("Black", "Hisp", "Age", "BMI", "BL.PD.avg")
pstrata_rhs <- paste(pstrata_covariate_names, collapse = " + ")
pstrata_data <- opt_ps_data %>%
  mutate(Z = TrtA, D = S) %>%
  select(Z, D, Y, all_of(pstrata_covariate_names)) %>%
  as.data.frame()

cace_type <- "Principal stratification (PStrata; monotonicity, ER=n/a)"
pstrata_row <- NULL

if (!requireNamespace("PStrata", quietly = TRUE)) {
  cat("未安装 PStrata，跳过贝叶斯 PS。\n")
  pstrata_row <- tibble(
    type = cace_type, estY1c = NA_real_, estY0c = NA_real_, estITTc = NA_real_,
    CI_Y1c_lower = NA_real_, CI_Y1c_upper = NA_real_,
    CI_Y0c_lower = NA_real_, CI_Y0c_upper = NA_real_,
    CI_ITTc_lower = NA_real_, CI_ITTc_upper = NA_real_,
    CI_ITTc_includes_zero = NA, CI_ITTc_significant = NA,
    se_ITTc = NA_real_, p_value = NA_real_,
    outcome = "Whole-mouth average pocket depth at visit 5 (V5.PD.avg, mm)",
    estimand = "Classical principal stratum effect: E[Y_1-Y_0|V=c]",
    remark = "未安装 PStrata，未运行。"
  )
} else {
  pstrata_fit <- tryCatch({
    set.seed(2026)
    model <- PStrata::PStrataModel(
      S.formula = as.formula(paste("Z + D ~", pstrata_rhs)),
      Y.formula = as.formula(paste("Y ~", pstrata_rhs)),
      Y.family = gaussian(),
      strata = c(n = "00", c = "01", a = "11"),
      # 原脚本 ER = NULL：n 层在 Z=1、a 层在 Z=0 无观测，配合默认 flat 先验
      # 会使后验无界，Stan 采样漂移到 1e13 量级。这里恢复传统 ER 假设。
      ER = c("n", "a"),
      prior_intercept = PStrata::prior_normal(0, 5),
      prior_coefficient = PStrata::prior_normal(0, 2.5),
      prior_sigma = PStrata::prior_inv_gamma(2, 1)
    )
    PStrata::fit(model, data = pstrata_data, chains = 4, iter = 2000,
                 warmup = 1000, cores = 1, seed = 2026,
                 control = list(adapt_delta = 0.99, max_treedepth = 15))
  }, error = function(e) { cat("PStrata 运行失败:", conditionMessage(e), "\n"); NULL })

  if (is.null(pstrata_fit)) {
    pstrata_row <- tibble(
      type = cace_type, estY1c = NA_real_, estY0c = NA_real_, estITTc = NA_real_,
      CI_Y1c_lower = NA_real_, CI_Y1c_upper = NA_real_,
      CI_Y0c_lower = NA_real_, CI_Y0c_upper = NA_real_,
      CI_ITTc_lower = NA_real_, CI_ITTc_upper = NA_real_,
      CI_ITTc_includes_zero = NA, CI_ITTc_significant = NA,
      se_ITTc = NA_real_, p_value = NA_real_,
      outcome = "Whole-mouth average pocket depth at visit 5 (V5.PD.avg, mm)",
      estimand = "Classical principal stratum effect: E[Y_1-Y_0|V=c]",
      remark = "PStrata 运行失败，未得到结果。"
    )
  } else {
    # --- 收敛诊断 ---
    ss <- tryCatch(rstan::summary(pstrata_fit$stanfit,
                                  pars = c("beta_S", "beta_G", "strata_prob"))$summary,
                   error = function(e) NULL)
    max_rhat <- if (!is.null(ss)) max(ss[, "Rhat"], na.rm = TRUE) else NA_real_
    min_neff <- if (!is.null(ss)) min(ss[, "n_eff"], na.rm = TRUE) else NA_real_
    n_div <- tryCatch(rstan::get_num_divergent(pstrata_fit$stanfit),
                      error = function(e) NA_integer_)
    cat("max Rhat =", round(max_rhat, 4), " min n_eff =", round(min_neff, 1),
        " divergent =", n_div, "\n")

    est <- PStrata::estimate(pstrata_fit)
    arr <- est$outcome_array
    s_names <- dimnames(arr)$S; z_names <- dimnames(arr)$Z
    ci_idx <- match("c", s_names)
    z0_idx <- grep("=0$", z_names)[1]; z1_idx <- grep("=1$", z_names)[1]

    y1_draws <- as.numeric(arr[ci_idx, z1_idx, ])
    y0_draws <- as.numeric(arr[ci_idx, z0_idx, ])
    eff_draws <- y1_draws - y0_draws

    # 主层比例后验（用于判断 complier 层是否几乎为空）
    strata_prob <- tryCatch(rstan::extract(pstrata_fit$stanfit, "strata_prob")[[1]],
                            error = function(e) NULL)
    pc_median <- if (!is.null(strata_prob)) median(strata_prob[, ci_idx]) else NA_real_

    converged <- is.finite(max_rhat) && max_rhat <= 1.1 &&
      is.finite(min_neff) && min_neff >= 200 &&
      (is.na(n_div) || n_div == 0) &&
      all(is.finite(c(mean(y1_draws), mean(y0_draws), sd(eff_draws)))) &&
      abs(mean(eff_draws)) < 100  # 量级兜底：结局单位是 mm

    cat("complier 主层后验中位数占比:", round(pc_median, 4), "\n")

    if (!converged) {
      cat("诊断未通过：不输出 PStrata 点估计，按不可识别处理。\n")
      pstrata_row <- tibble(
        type = cace_type, estY1c = NA_real_, estY0c = NA_real_, estITTc = NA_real_,
        CI_Y1c_lower = NA_real_, CI_Y1c_upper = NA_real_,
        CI_Y0c_lower = NA_real_, CI_Y0c_upper = NA_real_,
        CI_ITTc_lower = NA_real_, CI_ITTc_upper = NA_real_,
        CI_ITTc_includes_zero = NA, CI_ITTc_significant = NA,
        se_ITTc = NA_real_, p_value = NA_real_,
        outcome = "Whole-mouth average pocket depth at visit 5 (V5.PD.avg, mm)",
        estimand = "Classical principal stratum effect: E[Y_1-Y_0|V=c]",
        remark = paste0(
          "PStrata（ER=n/a，信息先验）MCMC 诊断未通过：max Rhat=", round(max_rhat, 3),
          "，min n_eff=", round(min_neff, 1), "，divergent=", n_div,
          "；complier 主层后验占比中位数=", round(pc_median, 4),
          "。与 IV 结果一致，提示 complier 层近乎为空、CACE 不可识别，故不报告点估计。")
      )
    } else {
      post_ci <- function(x) quantile(x, c(0.025, 0.975), names = FALSE)
      post_p <- function(x) 2 * min(mean(x <= 0), mean(x >= 0))
      ci_eff <- post_ci(eff_draws)
      pstrata_row <- tibble(
        type = cace_type,
        estY1c = mean(y1_draws), estY0c = mean(y0_draws), estITTc = mean(eff_draws),
        CI_Y1c_lower = post_ci(y1_draws)[1], CI_Y1c_upper = post_ci(y1_draws)[2],
        CI_Y0c_lower = post_ci(y0_draws)[1], CI_Y0c_upper = post_ci(y0_draws)[2],
        CI_ITTc_lower = ci_eff[1], CI_ITTc_upper = ci_eff[2],
        CI_ITTc_includes_zero = ci_eff[1] <= 0 & ci_eff[2] >= 0,
        CI_ITTc_significant = !(ci_eff[1] <= 0 & ci_eff[2] >= 0),
        se_ITTc = sd(eff_draws), p_value = post_p(eff_draws),
        outcome = "Whole-mouth average pocket depth at visit 5 (V5.PD.avg, mm)",
        estimand = "Classical principal stratum effect: E[Y_1-Y_0|V=c]",
        remark = paste0(
          "PStrata 贝叶斯 PS，主层 n=00/c=01/a=11（单调性，排除 defier），ER=c('n','a')，",
          "先验 intercept~N(0,5)、coef~N(0,2.5)、sigma~InvGamma(2,1)。",
          "MCMC 诊断：max Rhat=", round(max_rhat, 3), "，min n_eff=", round(min_neff, 1),
          "，divergent=", n_div, "；complier 主层后验占比中位数=", round(pc_median, 4),
          "。CI 为 95% 后验 credible interval。")
      )
    }
  }
}

# =============================================================================
# Principal type（全人群）：WeightingS / DRest
# =============================================================================
cat("\n=== Principal Type 估计 ===\n")
cat("使用协变量:", paste(covariate_names, collapse = ", "), "\n")

ps_results <- EstimateEffects_flex(
  data = opt_ps_data,
  covariate_names = covariate_names,
  estimators = c("WeightingS", "DRest"),
  verbose = TRUE
)

ps_results_with_ci <- ps_results %>%
  mutate(
    CI_ITTc_includes_zero = (CI_ITTc_lower <= 0) & (CI_ITTc_upper >= 0),
    CI_ITTc_significant = !CI_ITTc_includes_zero
  )

principal_type_remark <- paste0(
  "目标为全人群 principal type 效应，遵循主文 Assumptions 1-4：随机化、consistency、",
  "principal ignorability 和 cross-world independence；不需要单调性或排除限制。",
  "仅报告 WeightingS 与 DRest；WeightingS CI 为 Hájek sandwich 解析区间，",
  "DRest CI 为 EIF sandwich 解析区间。")

# =============================================================================
# 汇总
# =============================================================================
final_results <- bind_rows(
  tibble(
    type = "Naive",
    estY1c = naive_Y1c, estY0c = naive_Y0c, estITTc = naive_ITTc,
    CI_Y1c_lower = naive_CI_Y1c_lower, CI_Y1c_upper = naive_CI_Y1c_upper,
    CI_Y0c_lower = naive_CI_Y0c_lower, CI_Y0c_upper = naive_CI_Y0c_upper,
    CI_ITTc_lower = naive_CI_ITTc_lower, CI_ITTc_upper = naive_CI_ITTc_upper,
    p_value = 2 * pt(-abs(naive_ITTc / se_ITTc), df = df_welch),
    CI_ITTc_includes_zero = !naive_CI_ITTc_significant,
    CI_ITTc_significant = naive_CI_ITTc_significant,
    se_ITTc = se_ITTc,
    outcome = "Whole-mouth average pocket depth at visit 5 (V5.PD.avg, mm)",
    estimand = "Observed contrast: E[Y|Z=1,S=1]-E[Y|Z=0,S=0]",
    remark = "仅比较可观察亚组，不满足 principal stratification 识别假设，不应解释为 CACE。"
  ),
  iv_results,
  pstrata_row,
  ps_results_with_ci %>%
    mutate(
      outcome = "Whole-mouth average pocket depth at visit 5 (V5.PD.avg, mm)",
      estimand = "Whole-population principal type effect: E[Y_{1c}-Y_{0c}]",
      remark = principal_type_remark
    )
)

cat("\n=== 最终结果汇总 ===\n")
print(final_results %>% select(-remark), n = Inf, width = Inf)

cat("\n=== 估计目标与假设备注 ===\n")
for (i in seq_len(nrow(final_results))) {
  cat(final_results$type[i], "\n  估计目标: ", final_results$estimand[i],
      "\n  备注: ", final_results$remark[i], "\n", sep = "")
}

write.csv(final_results, "OPT_PS_Analysis_Results_CZ.csv", row.names = FALSE)
cat("\n结果已保存到: OPT_PS_Analysis_Results_CZ.csv\n")
