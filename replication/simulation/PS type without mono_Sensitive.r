# ============================================================
# 敏感分析：基于 Analytical CI 的 Tipping Point 分析
# ============================================================
#
# 本文件演示如何使用PS_Sensitivity_Functions.R进行敏感分析
# 包括：Tipping Point分析、热力图绘制
#
# 当前版本：使用 WeightingS 和 DRest 的解析 CI（Hájek/EIF sandwich）
# Bootstrap 算法已失活保留，供后期比较研究
#
# 依赖：PS_Functions.R, PS_Sensitivity_Functions.R
# ============================================================

# 1. 准备依赖
required_pkgs <- c("tidyverse","MatchIt","optmatch","ggplot2","doSNOW","foreach","parallel")
for (pkg in required_pkgs) {
  if (!require(pkg, character.only = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
    library(pkg, character.only = TRUE)
  }
}

# 2. 加载核心函数库
source("PS_Functions.R", encoding = "UTF-8")
source("PS_Sensitivity_Functions.R", encoding = "UTF-8")

# 3. 生成一份模拟数据
set.seed(20260303)
SampleSize <- 100
beta_a  <- c(0.5, 1.0, 0.2)
beta_c  <- c(-0.2,-1.0,-0.1)
beta_d  <- c(0.1,-0.2, 0.3)
beta_n  <- c(0, 0, 0)
beta0   <- 1.0
beta1   <- 0.5
beta2   <- 0.8
beta1_2 <- 0.3
beta3   <- c(0.3, 0.2, 0.5)

d1 <- 0.5
d0 <- -0.5

sim_data <- GenerateData(
  SampleSize = SampleSize,
  beta0 = beta0, beta1 = beta1, beta2 = beta2, beta1_2 = beta1_2,
  beta3 = beta3, beta_a = beta_a, beta_c = beta_c, beta_d = beta_d, beta_n = beta_n,
  d1=d1, d0=d0
) 

# 4. 输出模拟数据的基准效应估计（含解析 CI）
cat("\n=== 基准效应估计（未修正，含解析 CI） ===\n")
baseline_est <- EstimateEffects(sim_data,
                                estimators = c("WeightingS", "DRest"))
print(baseline_est)

# # [Bootstrap 已失活] 原基准 Bootstrap CI 计算，保留供后期比较：
# cat("\n=== 基准 Bootstrap 95% CI ===\n")
# baseline_ci <- CalculateBootstrapCI(sim_data, BootstrapN = 500, confidence_level = 0.95,
#                                     true_value = 1.6,
#                                     estimators = c("WeightingS", "MatchImp", "GLM model", "DRest"))
# print(baseline_ci)

# 5. 设定敏感性参数网格
ac_hat <- mean(sim_data$S[sim_data$TrtA == 1], na.rm = TRUE)
nc_hat <- 1 - mean(sim_data$S[sim_data$TrtA == 0], na.rm = TRUE)
cat(sprintf("\nPr(S=1|Z=1) = %.3f,  Pr(S=0|Z=0) = %.3f\n", ac_hat, nc_hat))

# 4 个等间隔的 c_prop（从略高于 0 到略低于 min(ac_hat, nc_hat)）
c_grid <- round(seq(0.1, min(ac_hat, nc_hat) *0.9, length.out = 4), 3)
c_grid <- c_grid[c_grid > 0]
cat(sprintf("c_prop 网格: %s\n", paste(c_grid, collapse = ", ")))

# 20×20 的 delta 网格
delta_vals <- seq(-2, 2, length.out = 20)

# 6. 运行 Tipping Point 敏感分析（使用解析 CI）
# 总网格点 = 4 × 20 × 20 = 1,600
estimator_type <- c("WeightingS", "DRest")
sens <- TippingPointAnalysis(
  data             = sim_data,
  c_prop           = c_grid,
  delta1_range     = delta_vals,
  delta0_range     = delta_vals,
  null_value       = 0,
  true_value       = 1.6,
  estimator_type   = estimator_type,
  ci_method        = "Analytical",
  confidence_level = 0.95,
  parallel         = TRUE,
  n_cores          = 10
)

# # [Bootstrap 已失活] 原 Bootstrap CI 版本，保留供后期比较：
# BootstrapN <- 1000
# estimator_type <- "DRest"
# sens <- TippingPointAnalysis(
#   data             = sim_data,
#   c_prop           = c_grid,
#   delta1_range     = delta_vals,
#   delta0_range     = delta_vals,
#   null_value       = 0,
#   true_value       = 1.6,
#   estimator_type   = estimator_type,
#   BootstrapN       = BootstrapN,
#   confidence_level = 0.95,
#   parallel         = TRUE,
#   n_cores          = 10
# )

# 保存分析结果
dir.create("output", showWarnings = FALSE)
timestamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
results_file <- file.path("output", sprintf("tipping_point_results_AnalyticalCI_%s.rds", timestamp))
saveRDS(sens, results_file)
cat(sprintf("\nTipping Point 分析结果已保存到: %s\n", results_file))

cat("\n=== Head of sensitivity grid ===\n")
print(head(sens %>% select(type, c_prop, delta1, delta0, estITTc,
                           CI_ITTc_lower, CI_ITTc_upper, CI_includes_0), 12))

summary_tbl <- sens %>%
  group_by(type, c_prop) %>%
  summarise(
    min_ITTc      = min(estITTc, na.rm = TRUE),
    max_ITTc      = max(estITTc, na.rm = TRUE),
    tipped_points = sum(is_tipped, na.rm = TRUE),
    total_points  = n(),
    .groups = "drop"
  )

cat("\n=== Summary by estimator & c_prop ===\n")
print(summary_tbl)

# 7. 为每个 estimator 和 c_prop 组合分别作图并保存
dir.create("output", showWarnings = FALSE)

for (est_type in estimator_type) {
  for (cp in c_grid) {
    plot_obj <- PlotTippingPoint(
      sensitivity_results = sens,
      select_type         = est_type,
      select_c_prop       = cp,
      show_sig_boundary   = TRUE
    )
    print(plot_obj)
    fname <- sprintf("output/tipping_point_CI_%s_AnalyticalCI_c%.3f.pdf", est_type, cp)
    ggsave(filename = fname, plot = plot_obj, width = 8, height = 5.5, dpi = 300)
    cat(sprintf("已保存: %s\n", fname))
  }
}

# 汇总分面图（每个 estimator 的 4 个 c_prop 一起）
for (est_type in estimator_type) {
  plot_facet <- PlotTippingPoint(
    sensitivity_results = sens,
    select_type         = est_type,
    select_c_prop       = c_grid,
    show_sig_boundary   = TRUE,
    facet_var           = "c_prop"
  )
  print(plot_facet)
  ggsave(filename = sprintf("output/tipping_point_CI_%s_AnalyticalCI_facet.pdf", est_type),
         plot = plot_facet,
         width = 14, height = 10, dpi = 300)
  cat(sprintf("已保存: output/tipping_point_CI_%s_AnalyticalCI_facet.pdf\n", est_type))
}

# 8. 示例：从保存的文件加载结果并作图
cat("\n=== 从保存的文件加载结果并作图示例 ===\n")
# 注意：实际使用时，请将下面的文件路径替换为上面保存的实际路径
# 例如：results_file <- "output/tipping_point_results_AnalyticalCI_20260428_120000.rds"
if (file.exists(results_file)) {
  cat(sprintf("从文件加载结果: %s\n", results_file))
  # 从文件加载结果
  loaded_sens <- readRDS(results_file)

  # 使用加载的结果作图（使用第一个 estimator 和第一个 c_prop）
  cat("使用加载的结果重新作图...\n")
  loaded_plot <- PlotTippingPoint(
    sensitivity_results = loaded_sens,
    select_type         = estimator_type[1],
    select_c_prop       = c_grid[1],
    show_sig_boundary   = TRUE
  )
  print(loaded_plot)

  # 保存重新生成的图
  loaded_plot_file <- sprintf("output/tipping_point_loaded_%s_c%.3f.pdf", estimator_type[1], c_grid[1])
  ggsave(filename = loaded_plot_file, plot = loaded_plot, width = 8, height = 5.5, dpi = 300)
  cat(sprintf("已保存: %s\n", loaded_plot_file))
} else {
  cat("警告：结果文件不存在，无法演示加载功能\n")
}
