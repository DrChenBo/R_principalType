# ============================================================================
# OPT_Analysis.R - OPT数据案例分析
# ============================================================================
#
# 本文件包含OPT数据的完整分析流程：
#   1. 数据加载和预处理
#   2. Naive estimator计算
#   3. PS estimators计算（WeightingS, DRest，含解析 CI）
#   4. 敏感分析（使用解析 CI）
#   5. 结果可视化
#
# 当前版本：使用 WeightingS 和 DRest 的解析 CI（Hájek/EIF sandwich）
# Bootstrap 算法已失活保留，供后期比较研究
#
# 依赖：PS_Functions.R, PS_Sensitivity_Functions.R
# ============================================================================

# 加载必要的包
library(medicaldata)
library(tidyverse)
library(MatchIt)
library(optmatch)
library(foreach)
library(ggplot2)

# 加载核心函数库
source("PS_Functions.R", encoding = "UTF-8")
source("PS_Sensitivity_Functions.R", encoding = "UTF-8")

# 创建输出目录
output_dir <- "output"
if (!dir.exists(output_dir)) {
  dir.create(output_dir)
  cat("已创建output目录\n")
}

# ============================================================================
# 1. 数据加载和预处理
# ============================================================================
cat("\n=== OPT数据分析 ===\n")

# 加载OPT数据
data(opt)
cat("原始数据维度:", dim(opt), "\n")

# 数据清洗和转换
opt2 <- filter(opt, EDC.necessary. != "   ") %>%
  mutate(Completed.EDC = str_trim(if_else(EDC.necessary. == "No ", "No", Completed.EDC)))

# 二分类因子必须显式映射为0/1，空白视为NA；与 OPT数据分析.r / _CZ.R 及论文一致
yes_no_to01 <- function(x) {
  x <- trimws(as.character(x))
  out <- rep(NA_real_, length(x))
  out[x == "Yes"] <- 1
  out[x == "No"] <- 0
  out
}

# 描述性统计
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

cat("\n=== 描述性统计 ===\n")
print(pocket_depth_summary)

# 数据转换：将OPT数据映射到PS分析所需格式
opt_ps_data <- opt2 %>%
  mutate(
    # 处理变量：T=1（处理组），C=0（对照组）
    TrtA = as.numeric(Group == "T"),
    # 伴发事件：Yes=1，No=0
    S = as.numeric(Completed.EDC == "Yes"),
    # 结局变量
    Y = V5.PD.avg,
    Birth.outcome = str_trim(Birth.outcome),
    Preg.ended...37.wk = str_trim(Preg.ended...37.wk),
    # 二分类协变量显式编码为0/1，连续协变量转为数值型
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
  ) %>%
  filter(Birth.outcome == "Live birth") %>%
  # 注意：移除White作为参考类别，避免种族变量的完全共线性
  select(TrtA, S, Y, Birth.outcome, Preg.ended...37.wk, Use.Alc, Drug.Add, Black, Nat.Am,
         Asian, Hisp, Age, BMI, Any.live.ptb.sb.sp.ab.in.ab, Gest.diab, BL.PD.avg) %>%
  na.omit()  # 移除缺失值

cat("\n=== 数据验证 ===\n")
cat("总样本量:", nrow(opt_ps_data), "\n")
cat("TrtA分布:\n")
print(table(opt_ps_data$TrtA))
cat("S分布:\n")
print(table(opt_ps_data$S))
cat("TrtA和S交叉表:\n")
print(table(TrtA = opt_ps_data$TrtA, S = opt_ps_data$S))

# 检查协变量的方差（识别常数变量）
cat("\n=== 协变量方差检查 ===\n")
cov_vars <- opt_ps_data %>%
  select(Use.Alc, Drug.Add, Black, Nat.Am, Asian, Hisp, Age, BMI,
         Any.live.ptb.sb.sp.ab.in.ab, Gest.diab, BL.PD.avg) %>%
  summarise(across(everything(), ~var(., na.rm = TRUE)))
print(t(cov_vars))

# 定义协变量名称
covariate_names <- c("Use.Alc", "Drug.Add", "Black", "Nat.Am",
                     "Asian", "Hisp", "Age", "BMI",
                      "BL.PD.avg")

# ============================================================================
# 2. Naive Estimator计算
# ============================================================================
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
cat("  Y_{1c} (处理组中完成EDC的Probing depth):", round(naive_Y1c, 2), "\n")
cat("    95% CI: [", round(naive_CI_Y1c_lower, 2), ",", round(naive_CI_Y1c_upper, 2), "]\n")
cat("  Y_{0c} (对照组中未完成EDC的Probing depth):", round(naive_Y0c, 2), "\n")
cat("    95% CI: [", round(naive_CI_Y0c_lower, 2), ",", round(naive_CI_Y0c_upper, 2), "]\n")
cat("  ITT_c (Complier平均因果效应):", round(naive_ITTc, 2), "\n")
cat("    95% CI: [", round(naive_CI_ITTc_lower, 2), ",", round(naive_CI_ITTc_upper, 2), "]\n")
cat("    统计显著性:", ifelse(naive_CI_ITTc_significant, "是", "否"), "\n")

# ============================================================================
# 3. Principal Type估计（含解析 CI）
# ============================================================================
cat("\n=== Principal Type 估计 ===\n")
cat("使用协变量:", paste(covariate_names, collapse = ", "), "\n")
cat("注意：White种族变量作为参考类别被移除\n\n")

ps_results <- EstimateEffects_flex(
  data = opt_ps_data,
  covariate_names = covariate_names,
  estimators = c("WeightingS", "DRest"),
  p_treat = 0.5,  # 1:1 设计分配概率，与 principalType::EstimateEffects(..., p_treat = 0.5) 一致
  verbose = TRUE  # 首次估计时显示诊断信息
)

print(ps_results)

# ============================================================================
# 4. 结果汇总（使用解析 CI）
# ============================================================================
cat("\n=== 结果汇总（含解析 95% CI）===\n")

# ps_results 已包含解析 CI 列：CI_ITTc_lower, CI_ITTc_upper, p_value
# 添加显著性标记
ps_results_with_sig <- ps_results %>%
  mutate(
    CI_ITTc_includes_zero = (CI_ITTc_lower <= 0) & (CI_ITTc_upper >= 0),
    CI_ITTc_significant = !CI_ITTc_includes_zero
  )

# # [Bootstrap 已失活] 原 Bootstrap CI 计算，保留供后期比较：
# cat("\n=== 计算Bootstrap置信区间 ===\n")
# BootstrapN <- 1000
# cat("Bootstrap重复次数:", BootstrapN, "\n")
# cat("置信水平:", confidence_level, "\n\n")
#
# set.seed(2026)
# SampleSize <- nrow(opt_ps_data)
#
# cat("开始Bootstrap采样...\n")
# BootstrapResults <- foreach(b = 1:BootstrapN, .combine = rbind,
#                             .packages = c("tidyverse", "MatchIt", "optmatch")) %do% {
#   if (b %% 100 == 0) cat("  完成", b, "/", BootstrapN, "\n")
#   bootstrap_indices <- sample(1:SampleSize, SampleSize, replace = TRUE)
#   bootstrap_data <- opt_ps_data[bootstrap_indices, ]
#   EstimateEffects_flex(bootstrap_data, covariate_names = covariate_names,
#                       estimators = c("WeightingS", "MatchImp", "GLM model","DRest"),
#                       verbose = FALSE)
# }
# cat("Bootstrap采样完成\n\n")
#
# # 计算置信区间
# CalculateCI <- function(estimates) {
#   alpha <- 1 - confidence_level
#   lower <- quantile(estimates, alpha / 2, na.rm = TRUE)
#   upper <- quantile(estimates, 1 - alpha / 2, na.rm = TRUE)
#   return(c(lower = lower, upper = upper))
# }
#
# CI_Results <- BootstrapResults %>%
#   group_by(type) %>%
#   summarise(
#     CI_Y1c_lower = CalculateCI(estY1c)[1],
#     CI_Y1c_upper = CalculateCI(estY1c)[2],
#     CI_Y0c_lower = CalculateCI(estY0c)[1],
#     CI_Y0c_upper = CalculateCI(estY0c)[2],
#     CI_ITTc_lower = CalculateCI(estITTc)[1],
#     CI_ITTc_upper = CalculateCI(estITTc)[2],
#     .groups = 'drop'
#   ) %>%
#   mutate(
#     CI_ITTc_includes_zero = (CI_ITTc_lower <= 0) & (CI_ITTc_upper >= 0),
#     CI_ITTc_significant = !CI_ITTc_includes_zero
#   )
#
# # 合并点估计和置信区间
# ps_results_with_ci <- ps_results %>%
#   left_join(CI_Results, by = "type")

# 合并naive和PS估计结果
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
  ps_results_with_sig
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

# 格式化输出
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

# 保存结果
output_file <- file.path(output_dir, "OPT_PS_Analysis_Results_AnalyticalCI.csv")
write.csv(final_results, output_file, row.names = FALSE)
cat("\n结果已保存到:", output_file, "\n")

# ============================================================================
# 5. 敏感分析（使用解析 CI）
# ============================================================================
cat("\n\n=== Tipping Point 敏感分析 ===\n")

# 设置c_prop值：从数据估计合理范围后选择4个值
ac_hat <- mean(opt_ps_data$S[opt_ps_data$TrtA == 1])
nc_hat <- 1 - mean(opt_ps_data$S[opt_ps_data$TrtA == 0])
max_c <- min(ac_hat, nc_hat) * 0.9
c_prop_values <- seq(0.1, max_c, length.out = 4)

cat("估计的比例:\n")
cat("  a+c (处理组中S=1的比例):", round(ac_hat, 3), "\n")
cat("  n+c (对照组中S=0的比例):", round(nc_hat, 3), "\n")
cat("\n选择的complier比例值:\n")
print(round(c_prop_values, 3))

# 设置敏感性参数范围
delta1_range <- seq(-1, 1, length.out = 100)
delta0_range <- seq(-1, 1, length.out = 100)

cat("\n敏感性参数范围:\n")
cat("  delta1:", range(delta1_range), "\n")
cat("  delta0:", range(delta0_range), "\n")
cat("  网格总数:", length(c_prop_values) * length(delta1_range) * length(delta0_range), "\n")

# 调用TippingPointAnalysis函数（使用解析 CI）
# chunk_size: 每块处理的网格点数；当前为4*100*100=40000个网格点
# checkpoint_dir: 指定后中间RDS文件保持在此目录，分析崩溃后可手动检查
set.seed(2026)
sensitivity_results <- TippingPointAnalysis(
  data             = opt_ps_data,
  c_prop           = c_prop_values,
  delta1_range     = delta1_range,
  delta0_range     = delta0_range,
  null_value       = 0,
  estimator_type   = c("WeightingS", "DRest"),
  covariate_names  = covariate_names,
  ci_method        = "Analytical",
  confidence_level = 0.95,
  parallel         = TRUE,
  n_cores          = 10,
  chunk_size       = NULL,
  checkpoint_dir   = file.path(output_dir, "tipping_chunks"),
  p_treat          = 0.5
)
cat("敏感分析完成\n")

# # [Bootstrap 已失活] 原 Bootstrap CI 版本，保留供后期比较：
# set.seed(2026)
# sensitivity_results <- TippingPointAnalysis(
#   data             = opt_ps_data,
#   c_prop           = c_prop_values,
#   delta1_range     = delta1_range,
#   delta0_range     = delta0_range,
#   null_value       = 0,
#   estimator_type   = "DRest",
#   covariate_names  = covariate_names,
#   ci_method        = "Bootstrap",
#   BootstrapN       = 1000,
#   confidence_level = 0.95,
#   parallel         = TRUE,
#   n_cores          = 10,
#   chunk_size       = 100,
#   checkpoint_dir   = file.path(output_dir, "tipping_chunks")
# )

# 保存敏感分析结果
sens_output_file <- file.path(output_dir, "OPT_Sensitivity_Analysis_Results_AnalyticalCI.csv")
write.csv(sensitivity_results, sens_output_file, row.names = FALSE)
cat("\n敏感分析结果已保存到:", sens_output_file, "\n")

# 显示部分结果
cat("\n敏感分析结果示例（前10行）:\n")
print(head(sensitivity_results %>%
             select(c_prop, delta1, delta0, estITTc, CI_ITTc_lower, CI_ITTc_upper, is_tipped), 10))

cat("\n敏感分析统计:\n")
cat("  CI包含0（tipped）的网格点数:",
    sum(sensitivity_results$is_tipped, na.rm = TRUE), "/", nrow(sensitivity_results), "\n")
cat("  tipped比例:",
    round(mean(sensitivity_results$is_tipped, na.rm = TRUE) * 100, 2), "%\n")

# ============================================================================
# 6. 绘制Tipping Point热力图
# ============================================================================
cat("\n=== 绘制Tipping Point热力图 ===\n")

# 为每个estimator和c_prop组合绘制单独的图
for (est_type in c("WeightingS", "DRest")) {
  for (cp in c_prop_values) {
    cat(sprintf("  绘制 %s, c_prop = %.3f 的热力图\n", est_type, cp))

    p <- PlotTippingPoint(
      sensitivity_results,
      select_type       = est_type,
      select_c_prop     = cp,
      show_sig_boundary = TRUE,
      facet_var         = NULL
    )

    print(p)

    filename <- file.path(output_dir, sprintf("OPT_TippingPoint_%s_cprop_%.3f.pdf", est_type, cp))
    ggsave(filename, plot = p, width = 8, height = 6)
    cat(sprintf("    已保存: %s\n", filename))
  }
}

# 绘制facet图（每个estimator的所有c_prop在一张图上）
cat("\n绘制facet热力图（所有c_prop）\n")

for (est_type in c("WeightingS", "DRest")) {
  p_facet <- PlotTippingPoint(
    sensitivity_results,
    select_type       = est_type,
    select_c_prop     = c_prop_values,
    show_sig_boundary = TRUE,
    facet_var         = "c_prop"
  )

  print(p_facet)

  filename_facet <- file.path(output_dir, sprintf("OPT_TippingPoint_%s_all_cprop.pdf", est_type))
  ggsave(filename_facet, plot = p_facet, width = 12, height = 10)
  cat("已保存:", filename_facet, "\n")
}

cat("\n=== OPT数据分析完成！===\n")
cat("\n所有输出文件已保存到:", output_dir, "目录\n")
cat("  - OPT_PS_Analysis_Results_AnalyticalCI.csv: PS估计结果（解析 CI）\n")
cat("  - OPT_Sensitivity_Analysis_Results_AnalyticalCI.csv: 敏感分析结果（解析 CI）\n")
cat("  - OPT_TippingPoint_{estimator}_cprop_*.pdf: 各estimator和c_prop的热力图\n")
cat("  - OPT_TippingPoint_{estimator}_all_cprop.pdf: 各estimator所有c_prop的汇总热力图\n")
