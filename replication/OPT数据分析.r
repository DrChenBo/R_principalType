#OPT数据分析
#install.packages("medicaldata")
library(medicaldata)
library(tidyverse)
library(MatchIt)
library(optmatch)
# install.packages("PStrata")
# library(PStrata)  # PStrata暂不运行

data(opt)
head(opt)

# 加载与 OPT_Analysis.R 相同的主类型函数库
source("PS_Functions.R", encoding = "UTF-8")
cat("已加载 PS_Functions.R\n")

opt2 <- filter(opt,EDC.necessary.!="   ") %>%
  mutate(Completed.EDC=str_trim(if_else(EDC.necessary.=="No ","No",Completed.EDC)))

# 按Group和Completed.EDC分组汇总visit 5全口平均牙周袋深度（mm）
pocket_depth_summary <- opt2 %>%
  group_by(Group, Completed.EDC) %>%
  summarise(
    n = n(),
    mean = mean(V5.PD.avg, na.rm = TRUE),
    sd = sd(V5.PD.avg, na.rm = TRUE),
    median = median(V5.PD.avg, na.rm = TRUE),
    min = min(V5.PD.avg, na.rm = TRUE),
    max = max(V5.PD.avg, na.rm = TRUE),
    .groups = "drop"
  )

print("=== 描述性统计 ===")
print(pocket_depth_summary)

# ============================================================================
# Principal Stratification 与 Principal Type 分析
# ============================================================================

# 数据转换：将OPT数据映射到PS分析所需格式
# 注意：二分类因子必须显式映射为0/1，不能直接用as.numeric()，
# 否则会得到因子水平编码（例如1/2/3），而不是Yes=1、No=0。
yes_no_to01 <- function(x) {
  x <- trimws(as.character(x))
  out <- rep(NA_real_, length(x))
  out[x == "Yes"] <- 1
  out[x == "No"] <- 0
  out
}

opt_ps_data <- opt2 %>%
  mutate(
    # 处理变量：T=1（处理组），C=0（对照组）
    TrtA = as.numeric(Group == "T"),
    # 伴发事件：Yes=1，No=0
    S = as.numeric(Completed.EDC == "Yes"),
    # 结局变量：visit 5全口平均牙周袋深度（mm）
    Y = V5.PD.avg,
    Birth.outcome = str_trim(Birth.outcome),
    Preg.ended...37.wk = str_trim(Preg.ended...37.wk),
    # 二分类协变量显式编码为0/1
    Use.Alc = yes_no_to01(Use.Alc),
    Drug.Add = yes_no_to01(Drug.Add),
    Black = yes_no_to01(Black),
    Nat.Am = yes_no_to01(Nat.Am),
    Asian = yes_no_to01(Asian),
    Hisp = yes_no_to01(Hisp),
    Age = as.numeric(Age),
    BMI = as.numeric(BMI),
    Any.live.ptb.sb.sp.ab.in.ab = yes_no_to01(Any.live.ptb.sb.sp.ab.in.ab),
    Gest.diab = yes_no_to01(Gest.diab),
    BL.PD.avg = as.numeric(BL.PD.avg)
  ) %>% filter(Birth.outcome=="Live birth") %>%
  # 注意：移除White作为参考类别，避免种族变量的完全共线性
  select(TrtA, S, Y, Birth.outcome, Preg.ended...37.wk,Use.Alc, Drug.Add, Black, Nat.Am,
         Asian, Hisp, Age, BMI, Any.live.ptb.sb.sp.ab.in.ab, Gest.diab, BL.PD.avg) %>%
  na.omit()  # 移除缺失值

# 检查协变量的方差（识别常数变量）
cat("\n=== 协变量方差检查 ===\n")
cov_vars <- opt_ps_data %>%
  select(Use.Alc, Drug.Add, Black, Nat.Am, Asian, Hisp, Age, BMI,
         Any.live.ptb.sb.sp.ab.in.ab, Gest.diab, BL.PD.avg) %>%
  summarise(across(everything(), ~var(., na.rm = TRUE)))
print(t(cov_vars))

# 数据验证
cat("\n=== 数据验证 ===\n")
cat("总样本量:", nrow(opt_ps_data), "\n")
cat("TrtA分布:\n")
print(table(opt_ps_data$TrtA))
cat("S分布:\n")
print(table(opt_ps_data$S))
cat("TrtA和S交叉表:\n")
print(table(TrtA = opt_ps_data$TrtA, S = opt_ps_data$S))

# 计算Naive Estimator
cat("\n=== Naive Estimator ===\n")
naive_results <- opt_ps_data %>%
  group_by(TrtA, S) %>%
  summarise(mean_Y = mean(Y), n = n(), .groups = "drop")

print(naive_results)

# 计算Y_{1c}和Y_{0c}的naive估计
naive_Y1c <- naive_results %>% filter(TrtA == 1, S == 1) %>% pull(mean_Y)
naive_Y0c <- naive_results %>% filter(TrtA == 0, S == 0) %>% pull(mean_Y)
naive_ITTc <- naive_Y1c - naive_Y0c

# 计算Naive estimator的置信区间（基于正态分布）
# 提取各组的详细统计信息
confidence_level <- 0.95

group_1c <- opt_ps_data %>% filter(TrtA == 1, S == 1)
group_0c <- opt_ps_data %>% filter(TrtA == 0, S == 0)

n_1c <- nrow(group_1c)
n_0c <- nrow(group_0c)
var_1c <- var(group_1c$Y)
var_0c <- var(group_0c$Y)

# ITTc的标准误
se_ITTc <- sqrt(var_1c / n_1c + var_0c / n_0c)

# 使用t分布计算置信区间（自由度使用Welch-Satterthwaite公式）
df <- (var_1c / n_1c + var_0c / n_0c)^2 /
      ((var_1c / n_1c)^2 / (n_1c - 1) + (var_0c / n_0c)^2 / (n_0c - 1))
t_critical <- qt(1 - (1 - confidence_level) / 2, df = df)

naive_CI_ITTc_lower <- naive_ITTc - t_critical * se_ITTc
naive_CI_ITTc_upper <- naive_ITTc + t_critical * se_ITTc
naive_CI_ITTc_significant <- !((naive_CI_ITTc_lower <= 0) & (naive_CI_ITTc_upper >= 0))

# Y1c和Y0c的置信区间
se_Y1c <- sqrt(var_1c / n_1c)
se_Y0c <- sqrt(var_0c / n_0c)
t_critical_1c <- qt(1 - (1 - confidence_level) / 2, df = n_1c - 1)
t_critical_0c <- qt(1 - (1 - confidence_level) / 2, df = n_0c - 1)

naive_CI_Y1c_lower <- naive_Y1c - t_critical_1c * se_Y1c
naive_CI_Y1c_upper <- naive_Y1c + t_critical_1c * se_Y1c
naive_CI_Y0c_lower <- naive_Y0c - t_critical_0c * se_Y0c
naive_CI_Y0c_upper <- naive_Y0c + t_critical_0c * se_Y0c

cat("\nNaive估计:\n")
cat("  Y_{1c} (处理组中完成EDC的visit 5全口平均牙周袋深度，mm):", round(naive_Y1c, 2), "\n")
cat("    95% CI: [", round(naive_CI_Y1c_lower, 2), ",", round(naive_CI_Y1c_upper, 2), "]\n")
cat("  Y_{0c} (对照组中未完成EDC的visit 5全口平均牙周袋深度，mm):", round(naive_Y0c, 2), "\n")
cat("    95% CI: [", round(naive_CI_Y0c_lower, 2), ",", round(naive_CI_Y0c_upper, 2), "]\n")
cat("  Naive组间差异（非CACE）:", round(naive_ITTc, 2), "\n")
cat("    95% CI: [", round(naive_CI_ITTc_lower, 2), ",", round(naive_CI_ITTc_upper, 2), "]\n")
cat("    统计显著性:", ifelse(naive_CI_ITTc_significant, "是", "否"), "\n")

# 定义协变量名称（White作为参考类别）
covariate_names <- c("Use.Alc", "Drug.Add", "Black", "Nat.Am",
                     "Asian", "Hisp", "Age", "BMI", "BL.PD.avg")

# ============================================================================
# PStrata Bayesian mixture
# ----------------------------------------------------------------------------
# 2026-12-04：在当前数据口径下PStrata不收敛，暂时不再重跑。
# 下面整段PStrata代码已临时停用；如需恢复，请取消if(FALSE)包裹并重新运行。
if (FALSE) {
# ============================================================================
# Principal Stratification：PStrata Bayesian mixture
# （monotonicity成立、不使用排除限制ER）
# ============================================================================
# 估计目标为潜在complier主层内的局部效应 E[Y_1 - Y_0 | V = c]，
# 与下文全人群principal type效应 E[Y_{1c} - Y_{0c}] 不同。
# PStrata通过strata定义排除defier："01" = D(0)=0, D(1)=1。
# ER=NULL表示不对never-taker/always-taker施加排除限制，允许分配Z对Y有直接效应。
# 识别依赖贝叶斯结局/主层模型和principal ignorability式的可分离性假设。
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
if (!nzchar(Sys.which("make"))) {
  stop("PStrata 需要 Stan 编译环境；当前机器未检测到 Rtools/make。请安装 Rtools 4.5 并重启 R 后再运行。")
}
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
  chains = 4,
  iter = 2000,
  warmup = 1000,
  cores = 1,
  seed = 2026,
  control = list(adapt_delta = 0.99, max_treedepth = 15)
)

pstrata_estimates <- PStrata::estimate(pstrata_fit)
pstrata_arr <- pstrata_estimates$outcome_array
pstrata_s_names <- dimnames(pstrata_arr)$S
pstrata_z_names <- dimnames(pstrata_arr)$Z
pstrata_complier_index <- match("c", pstrata_s_names)
pstrata_z0_index <- grep("=0$", pstrata_z_names)[1]
pstrata_z1_index <- grep("=1$", pstrata_z_names)[1]
if (is.na(pstrata_complier_index) ||
    is.na(pstrata_z0_index) || is.na(pstrata_z1_index)) {
  stop("无法从PStrata结果中定位complier主层或Z=0/1水平")
}

pstrata_y1c_draws <- as.numeric(pstrata_arr[pstrata_complier_index, pstrata_z1_index, ])
pstrata_y0c_draws <- as.numeric(pstrata_arr[pstrata_complier_index, pstrata_z0_index, ])
pstrata_effect_draws <- pstrata_y1c_draws - pstrata_y0c_draws

posterior_ci <- function(x) {
  quantile(x, c(0.025, 0.975), names = FALSE)
}
posterior_p <- function(x) {
  2 * min(mean(x <= 0), mean(x >= 0))
}

pstrata_estY1c <- mean(pstrata_y1c_draws)
pstrata_estY0c <- mean(pstrata_y0c_draws)
pstrata_est <- mean(pstrata_effect_draws)
pstrata_se <- sd(pstrata_effect_draws)
pstrata_ci <- posterior_ci(pstrata_effect_draws)
pstrata_ci_y1c <- posterior_ci(pstrata_y1c_draws)
pstrata_ci_y0c <- posterior_ci(pstrata_y0c_draws)
pstrata_p_value <- posterior_p(pstrata_effect_draws)

if (!all(is.finite(c(pstrata_estY1c, pstrata_estY0c, pstrata_est,
                     pstrata_se, pstrata_ci, pstrata_ci_y1c, pstrata_ci_y0c)))) {
  stop("PStrata未能得到有限的complier主层后验结果")
}

cace_type <- "Principal stratification (PStrata; monotonicity, no ER)"
cace_results <- tibble(
  type = cace_type,
  estY1c = pstrata_estY1c,
  estY0c = pstrata_estY0c,
  estITTc = pstrata_est,
  CI_Y1c_lower = pstrata_ci_y1c[1],
  CI_Y1c_upper = pstrata_ci_y1c[2],
  CI_Y0c_lower = pstrata_ci_y0c[1],
  CI_Y0c_upper = pstrata_ci_y0c[2],
  CI_ITTc_lower = pstrata_ci[1],
  CI_ITTc_upper = pstrata_ci[2],
  CI_ITTc_includes_zero = pstrata_ci[1] <= 0 & pstrata_ci[2] >= 0,
  CI_ITTc_significant = !(pstrata_ci[1] <= 0 & pstrata_ci[2] >= 0),
  se_ITTc = pstrata_se,
  p_value = pstrata_p_value
)

cat("\n=== Principal Stratification：PStrata（单调性，不使用ER）===\n")
cat("  主层定义：n=00, c=01, a=11；已排除defier=10\n")
cat("  ER设定：NULL（不施加排除限制）\n")
cat("  Complier CACE (mm):", round(cace_results$estITTc, 4), "\n")
cat("  后验SD:", round(cace_results$se_ITTc, 4), "\n")
cat("  95% credible interval: [", round(cace_results$CI_ITTc_lower, 4), ",",
    round(cace_results$CI_ITTc_upper, 4), "]\n")
cat("  假设：随机化、一致性、单调性、positivity，以及贝叶斯主层/结局模型",
    "所需的principal ignorability式可分离性；不使用排除限制。\n")
cat("  注意：首次运行Stan编译可能较慢。\n")
} # end if(FALSE) PStrata disabled

# 调用函数进行全人群principal type估计
cat("\n=== Principal Type 估计 ===\n")
cat("使用协变量:", paste(covariate_names, collapse = ", "), "\n")
cat("注意：White种族变量作为参考类别被移除\n\n")

ps_results <- EstimateEffects_flex(
  data = opt_ps_data,
  covariate_names = covariate_names,
  estimators = c("WeightingS", "DRest"),
  verbose = TRUE
)

# 与 OPT_Analysis.R 一致：使用函数库返回的 Hájek/EIF sandwich 解析 CI
ps_results_with_ci <- ps_results %>%
  mutate(
    CI_ITTc_includes_zero = (CI_ITTc_lower <= 0) & (CI_ITTc_upper >= 0),
    CI_ITTc_significant = !CI_ITTc_includes_zero
  )

# 合并naive、principal type估计结果
principal_type_remark <- paste0(
  "目标为全人群principal type效应，遵循主文Assumptions 1-4：随机化、consistency、",
  "principal ignorability和cross-world independence；不需要单调性或排除限制。",
  "本版本将二分类协变量中的空白显式视为NA并剔除；",
  "仅报告WeightingS与DRest；WeightingS CI为Hájek sandwich解析区间，DRest CI为EIF sandwich解析区间。"
)

final_results <- bind_rows(
  tibble(
    type = "Naive",
    estY1c = naive_Y1c,
    estY0c = naive_Y0c,
    estITTc = naive_ITTc,
    CI_Y1c_lower = naive_CI_Y1c_lower,
    CI_Y1c_upper = naive_CI_Y1c_upper,
    CI_Y0c_lower = naive_CI_Y0c_lower,
    CI_Y0c_upper = naive_CI_Y0c_upper,
    CI_ITTc_lower = naive_CI_ITTc_lower,
    CI_ITTc_upper = naive_CI_ITTc_upper,
    p_value = 2 * pt(-abs(naive_ITTc / se_ITTc), df = df),
    CI_ITTc_includes_zero = !naive_CI_ITTc_significant,
    CI_ITTc_significant = naive_CI_ITTc_significant
  ),
  ps_results_with_ci
) %>%
  mutate(
    outcome = "Whole-mouth average pocket depth at visit 5 (V5.PD.avg, mm)",
    estimand = case_when(
      type == "Naive" ~ "Observed contrast: E[Y|Z=1,S=1]-E[Y|Z=0,S=0]",
      TRUE ~ "Whole-population principal type effect: E[Y_{1c}-Y_{0c}]"
    ),
    remark = case_when(
      type == "Naive" ~ "仅比较可观察亚组，不满足principal stratification识别假设，不应解释为CACE。",
      TRUE ~ principal_type_remark
    )
  )

cat("\n=== 最终结果汇总（含95%置信区间）===\n")
print(final_results %>% select(-remark), n = Inf, width = Inf)

# 格式化输出，更易读
cat("\n=== 格式化结果 ===\n")
final_results %>%
  mutate(
    Y1c_CI = ifelse(is.na(CI_Y1c_lower), NA_character_,
                    sprintf("[%.2f, %.2f]", CI_Y1c_lower, CI_Y1c_upper)),
    Y0c_CI = ifelse(is.na(CI_Y0c_lower), NA_character_,
                    sprintf("[%.2f, %.2f]", CI_Y0c_lower, CI_Y0c_upper)),
    ITTc_CI = sprintf("[%.2f, %.2f]", CI_ITTc_lower, CI_ITTc_upper),
    P_value = sprintf("%.4f", p_value),
    Significant = ifelse(CI_ITTc_significant, "是", "否")
  ) %>%
  select(type, estY1c, Y1c_CI, estY0c, Y0c_CI, estITTc, ITTc_CI, P_value, Significant) %>%
  print(n = Inf)

cat("\n=== 估计目标与假设备注 ===\n")
for (i in seq_len(nrow(final_results))) {
  cat(final_results$type[i], "\n",
      "  估计目标: ", final_results$estimand[i], "\n",
      "  备注: ", final_results$remark[i], "\n", sep = "")
}

# 保存结果（estimand和remark列同步写入CSV）
# 先写普通UTF-8，再手动加BOM，避免Excel把中文备注识别成乱码。
write_utf8_bom_csv <- function(x, path) {
  tmp <- tempfile(fileext = ".csv")
  write.csv(x, tmp, row.names = FALSE, fileEncoding = "UTF-8")
  bytes <- c(charToRaw("\ufeff"), readBin(tmp, "raw", file.info(tmp)$size))
  writeBin(bytes, path)
  unlink(tmp)
}
write_utf8_bom_csv(final_results, "OPT_PS_Analysis_Results.csv")
cat("\n结果已保存到: OPT_PS_Analysis_Results.csv（UTF-8 BOM）\n")
