# ============================================================================
# OPT数据 - Tipping Point 敏感分析
# 针对DRest estimator进行敏感分析
# ============================================================================

# 加载必要的包
library(tidyverse)
library(MatchIt)
library(optmatch)
library(foreach)

# 加载PS方法函数（与主分析保持一致，使用带CI的版本）
source("PS_Functions.R", encoding = "UTF-8")

# 加载OPT数据分析结果
if (!exists("opt_ps_data") || !exists("final_results")) {
  cat("需要先运行 OPT数据分析.r 生成数据\n")
  cat("正在加载数据...\n")
  source("OPT数据分析.r", encoding = "UTF-8")
}

cat("\n\n=== Tipping Point 敏感分析 ===\n")

# 从数据估计 a+c 和 n+c 的比例
ac_hat <- mean(opt_ps_data$S[opt_ps_data$TrtA == 1])
nc_hat <- 1 - mean(opt_ps_data$S[opt_ps_data$TrtA == 0])

cat("估计的比例:\n")
cat("  a+c (处理组中S=1的比例):", round(ac_hat, 3), "\n")
cat("  n+c (对照组中S=0的比例):", round(nc_hat, 3), "\n")

# 选择4个c_prop值（基于数据估计）
max_c <- min(ac_hat, nc_hat) * 0.9  # 最大不超过min(ac_hat, nc_hat)的90%
c_prop_values <- seq(0.1, max_c, length.out = 4)
cat("\n选择的complier比例值:\n")
print(round(c_prop_values, 3))

# 设置敏感性参数范围
delta1_range <- seq(-1, 1, length.out = 21)  # 21个点
delta0_range <- seq(-1, 1, length.out = 21)  # 21个点

cat("\n敏感性参数范围:\n")
cat("  delta1:", range(delta1_range), "\n")
cat("  delta0:", range(delta0_range), "\n")
cat("  网格总数:", length(c_prop_values) * length(delta1_range) * length(delta0_range), "\n")

# 获取naive估计值（DRest）
naive_DRest <- final_results %>% filter(type == "DRest")

cat("\nNaive DRest估计:\n")
cat("  ITTc:", round(naive_DRest$estITTc, 2), "\n")
cat("  95% CI: [", round(naive_DRest$CI_ITTc_lower, 2), ",",
    round(naive_DRest$CI_ITTc_upper, 2), "]\n")

# 构建网格
grid <- expand.grid(
  c_prop = c_prop_values,
  delta1 = delta1_range,
  delta0 = delta0_range,
  stringsAsFactors = FALSE
)
total_runs <- nrow(grid)

cat("\n开始敏感分析...\n")
cat("总网格点数:", total_runs, "\n")

# 单次运行函数
run_sensitivity <- function(i) {
  cp <- grid$c_prop[i]
  d1 <- grid$delta1[i]
  d0 <- grid$delta0[i]

  a_over_ac <- (ac_hat - cp) / ac_hat
  n_over_nc <- (nc_hat - cp) / nc_hat

  # 个体层面修正Y
  data_corrected <- opt_ps_data
  data_corrected$Y[opt_ps_data$TrtA == 1 & opt_ps_data$S == 1] <-
    opt_ps_data$Y[opt_ps_data$TrtA == 1 & opt_ps_data$S == 1] - a_over_ac * d1
  data_corrected$Y[opt_ps_data$TrtA == 0 & opt_ps_data$S == 0] <-
    opt_ps_data$Y[opt_ps_data$TrtA == 0 & opt_ps_data$S == 0] - n_over_nc * d0

  # 点估计（只计算DRest）
  point_est <- EstimateEffects_flex(
    data_corrected,
    covariate_names = covariate_names,
    estimators = "DRest",
    verbose = FALSE
  )

  # 返回结果
  point_est %>%
    mutate(
      c_prop = cp,
      delta1 = d1,
      delta0 = d0,
      a_over_ac = a_over_ac,
      n_over_nc = n_over_nc
    )
}

# 串行运行（带进度显示）
set.seed(2026)
sensitivity_start_time <- proc.time()[3]

sensitivity_results <- foreach(i = 1:total_runs, .combine = rbind,
                               .packages = c("tidyverse", "MatchIt", "optmatch")) %do% {
  if (i %% 500 == 0 || i == total_runs) {
    elapsed <- proc.time()[3] - sensitivity_start_time
    remaining <- elapsed / i * (total_runs - i)
    pct <- round(i / total_runs * 100)
    cat(sprintf("\r  %3d%%  已用: %.0f秒  |  预计剩余: %.0f秒   ", pct, elapsed, remaining))
    flush.console()
  }
  run_sensitivity(i)
}
cat("\n敏感分析完成\n")

# 合并naive信息
sensitivity_results <- sensitivity_results %>%
  mutate(
    naive_ITTc = naive_DRest$estITTc,
    naive_CI_lower = naive_DRest$CI_ITTc_lower,
    naive_CI_upper = naive_DRest$CI_ITTc_upper,
    dist_from_naive = estITTc - naive_ITTc,
    effect_flipped = sign(estITTc) != sign(naive_ITTc)
  )

# 保存敏感分析结果
write.csv(sensitivity_results, "OPT_Sensitivity_Analysis_Results.csv", row.names = FALSE)
cat("\n敏感分析结果已保存到: OPT_Sensitivity_Analysis_Results.csv\n")

# 显示部分结果
cat("\n敏感分析结果示例（前10行）:\n")
print(head(sensitivity_results %>%
             select(c_prop, delta1, delta0, estITTc, dist_from_naive, effect_flipped), 10))

cat("\n敏感分析统计:\n")
cat("  效应方向翻转的网格点数:", sum(sensitivity_results$effect_flipped), "/", total_runs, "\n")
cat("  效应方向翻转的比例:", round(mean(sensitivity_results$effect_flipped) * 100, 2), "%\n")

# ============================================================================
# 绘制Tipping Point热力图
# ============================================================================

# 加载PlotTippingPoint函数
source("PS_Sensitivity_Functions.R", encoding = "UTF-8")

# 现在EstimateEffects_flex已经返回CI列，直接沿用
sensitivity_results_with_ci <- sensitivity_results

cat("\n绘制热力图...\n")

# 创建output目录（如果不存在）
output_dir <- "output"
if (!dir.exists(output_dir)) {
  dir.create(output_dir)
  cat("已创建output目录\n")
}

# 为每个c_prop值绘制单独的图
library(ggplot2)

for (cp in c_prop_values) {
  cat(sprintf("  绘制 c_prop = %.3f 的热力图\n", cp))

  p <- PlotTippingPoint(
    sensitivity_results_with_ci,
    select_type = "DRest",
    select_c_prop = cp,
    show_sig_boundary = TRUE
  )

  # 保存图片到output目录
  filename <- file.path(output_dir, sprintf("OPT_TippingPoint_DRest_cprop_%.3f.pdf", cp))
  ggsave(filename, plot = p, width = 8, height = 6)
  cat(sprintf("    已保存: %s\n", filename))
}

# 绘制facet图（所有c_prop在一张图上）
cat("\n绘制facet热力图（所有c_prop）\n")
p_facet <- PlotTippingPoint(
  sensitivity_results_with_ci,
  select_type = "DRest",
  select_c_prop = c_prop_values,
  show_sig_boundary = TRUE,
  facet_var = "c_prop"
)
print(p_facet)
filename_facet <- file.path(output_dir, "OPT_TippingPoint_DRest_all_cprop.pdf")
ggsave(filename_facet, plot = p_facet, width = 12, height = 10)
cat("已保存:", filename_facet, "\n")

cat("\n热力图绘制完成！\n")
