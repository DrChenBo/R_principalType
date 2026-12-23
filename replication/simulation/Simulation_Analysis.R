# ============================================================================
# Simulation_Analysis.R - 主效应类型模拟分析
# ============================================================================
# 本文件包含完整的模拟试验代码，包括：
# - 调用PS_Functions.R和PS_Sensitivity_Functions.R中的函数
# - 并行计算模拟
# - Bootstrap置信区间计算
# - 结果可视化和保存
# ============================================================================

#Setup environment
# .vsc.attach() # 加载Visual Studio Code的调试功能（注释掉以在命令行执行）

# 加载核心函数库
source("PS_Functions.R", encoding = "UTF-8")
source("PS_Sensitivity_Functions.R", encoding = "UTF-8")

# 加载必要的包
library(tidyverse)
library(reshape2)
library(lubridate)
library(foreach)
library(doSNOW)
library(broom)
library(MatchIt)
library(optmatch)
library(parallel)
library(doRNG)
library(ggplot2)

# 设置输出目录
FolderLocation <- paste0(getwd(),"/output/")
if (!dir.exists(FolderLocation)) {
  dir.create(FolderLocation)
  cat("已创建output目录\n")
}

# 检测可用核心数
cores <- detectCores(logical = F)
# 确保至少使用1个核心
cores_to_use <- max(1, cores-8)

# 初始化模拟结果数据框
Simu <- tribble(~sim,~type,~estY1c,~estY0c,~estITTc,~Y1c,~Y0c)

# 模拟输入的估计器类型（仅使用解析CI估计量）
estimator_choices <- c("WeightingS", "DRest")

# ============================================================================
# 模拟参数设置
# ============================================================================

starttime=proc.time()
cl <- makeCluster(cores_to_use)
registerDoSNOW(cl)

SimN=10000;SampleSize=100
true_value <- 1.6  # 真实的ITT效应值（用于计算CI覆盖率）
# Bootstrap CI选项（已失活，保留供后期比较研究）
# calculate_bootstrap_ci <- TRUE
# bootstrap_n <- 50  # 每次模拟的bootstrap次数
# 注意：启用bootstrap CI会显著增加计算时间

# 设置带时间显示的进度条
# 记录开始时间
progress_start_time <- Sys.time()

# 格式化时间为 时:分:秒
format_time <- function(seconds) {
  hours <- floor(seconds / 3600)
  minutes <- floor((seconds %% 3600) / 60)
  secs <- floor(seconds %% 60)
  sprintf("%02d:%02d:%02d", hours, minutes, secs)
}

# 自定义进度显示函数（不使用txtProgressBar以避免重叠）
progress <- function(n) {
  # 计算已用时间
  elapsed_time <- as.numeric(difftime(Sys.time(), progress_start_time, units = "secs"))

  # 估算剩余时间
  if (n > 0) {
    avg_time_per_iter <- elapsed_time / n
    remaining_iters <- SimN - n
    estimated_remaining <- avg_time_per_iter * remaining_iters

    # 格式化并显示时间信息
    cat(sprintf("\r已用时间: %s | 预计剩余: %s | 进度: %d/%d (%.1f%%)    ",
                format_time(elapsed_time),
                format_time(estimated_remaining),
                n, SimN, (n/SimN)*100))
    flush.console()  # 确保立即显示
  }
}
opts <- list(progress = progress)

# 设置回归系数向量beta_u
# 主类包括a(Always taker), c(Complier), d(Defier), n(Never taker)
beta_a <- c(0.5, 1, 0.2)  # a类的回归系数
beta_c <- c(-0.2, -1, -0.1)  # c类的回归系数
beta_d <- c(0.1, -0.2, 0.3)   # d类的回归系数
beta_n <- c(0, 0, 0)           # n类的回归系数（作为对照组）

# 设置结果变量Y的回归系数
beta0 <- 1.0  # 截距
beta1 <- 0.5  # Z的系数
beta2 <- 0.8  # S_Z的系数
beta1_2 <- 0.3 # Z*S_Z交互项系数
beta3 <- c(0.3, 0.2, 0.5)  # X各变量的系数

# ============================================================================
# 并行模拟循环
# ============================================================================

#Sim1trail <- GenerateData(SampleSize=10000,beta0=beta0,beta1=beta1,beta2=beta2,beta1_2=beta1_2,beta3=beta3,beta_a=beta_a,beta_c=beta_c,beta_d=beta_d,beta_n=beta_n)
#group_by(Sim1trail,TrtA) %>% summarise(mean=mean(Y),SD=sd(Y))

registerDoRNG(seed = 999)
Simu <- foreach (n = 1: SimN, .combine = rbind, .packages =c("tidyverse","MatchIt","optmatch" ), .options.snow = opts)  %dopar% {
  data <- GenerateData(SampleSize=SampleSize, beta0=beta0, beta1=beta1,
                     beta2=beta2, beta1_2=beta1_2, beta3=beta3,
                     beta_a=beta_a, beta_c=beta_c,
                     beta_d=beta_d, beta_n=beta_n,
                     d1=0,d0=0)

  # if (calculate_bootstrap_ci) {
  #   # 计算bootstrap CI（传递真实值参数）
  #   ci_results <- CalculateBootstrapCI(
  #     data,
  #     BootstrapN = bootstrap_n,
  #     true_value = true_value,
  #     estimators = estimator_choices
  #   )
  #
  #   # 获取点估计
  #   point_estimates <- EstimateEffects(data, estimators = estimator_choices)
  #
  #   # 合并结果
  #   point_estimates %>%
  #     left_join(ci_results, by="type") %>%
  #     mutate(sim=n)
  # } else {
  # 计算点估计（含解析CI）
  EstimateEffects(data, estimators = estimator_choices) %>%
    mutate(sim=n)
  # }
}

# 关闭集群
cat("\n")  # 进度显示结束后换行
stopCluster(cl)

# ============================================================================
# 结果分析和汇总
# ============================================================================

Simu <- mutate(Simu,
               BisPopITTc  = estITTc - true_value,
               MSEPopITTc  = BisPopITTc^2,
               #WeighingS DRest p 值的显著性判断
               significant = !is.na(p_value) & p_value < 0.05,
               CI_covers   = CI_ITTc_lower <= true_value & CI_ITTc_upper >= true_value)
endtime=proc.time()
time=endtime-starttime
print(paste0('执行时间：',time[3][[1]]/60,'分'))

# 各估计方法的汇总统计
#summary(filter(Simu,type=="WeightingG"))
summary(filter(Simu,type=="WeightingS"))
#summary(filter(Simu,type=="MatchImp"))
#summary(filter(Simu,type=="GLM model"))
summary(filter(Simu,type=="DRest"))

# 如果启用了bootstrap CI，显示和保存CI结果（已失活，保留供后期比较研究）
# if (calculate_bootstrap_ci) {
#   print("Bootstrap CI结果摘要：")
#   CI_Summary <- Simu %>%
#     group_by(type) %>%
#     summarise(
#       mean_CI_Y1c_lower = mean(CI_Y1c_lower, na.rm=TRUE),
#       mean_CI_Y1c_upper = mean(CI_Y1c_upper, na.rm=TRUE),
#       mean_CI_Y0c_lower = mean(CI_Y0c_lower, na.rm=TRUE),
#       mean_CI_Y0c_upper = mean(CI_Y0c_upper, na.rm=TRUE),
#       mean_CI_ITTc_lower = mean(CI_ITTc_lower, na.rm=TRUE),
#       mean_CI_ITTc_upper = mean(CI_ITTc_upper, na.rm=TRUE),
#       # CI覆盖率
#       coverage_ITTc = mean(CI_ITTc_cover, na.rm=TRUE),
#       .groups='drop'
#     )
#   print(CI_Summary)
#
#   # 保存包含CI的完整结果
#   write.csv(Simu, paste0(FolderLocation, "Simulation_with_BootstrapCI_n", SampleSize, ".csv"), row.names=FALSE)
#   write.csv(CI_Summary, paste0(FolderLocation, "CI_Coverage_Summary_n", SampleSize, ".csv"), row.names=FALSE)
#   print(paste0("完整结果已保存到：", FolderLocation, "Simulation_with_BootstrapCI_n", SampleSize, ".csv"))
#   print(paste0("CI覆盖率汇总已保存到：", FolderLocation, "CI_Coverage_Summary_n", SampleSize, ".csv"))
# }

# 解析CI汇总统计（按估计方法分组）
CI_Summary_Analytical <- Simu %>%
  group_by(type) %>%
  summarise(
    mean_estY1c        = mean(estY1c,          na.rm = TRUE),
    mean_estY0c        = mean(estY0c,          na.rm = TRUE),
    mean_estITTc       = mean(estITTc,         na.rm = TRUE),
    bias_ITTc          = mean(BisPopITTc,      na.rm = TRUE),
    mse_ITTc           = mean(MSEPopITTc, na.rm = TRUE),
    mean_CI_lower      = mean(CI_ITTc_lower,   na.rm = TRUE),
    mean_CI_upper      = mean(CI_ITTc_upper,   na.rm = TRUE),
    mean_CI_width      = mean(CI_ITTc_upper - CI_ITTc_lower, na.rm = TRUE),
    coverage_ITTc      = mean(CI_covers,       na.rm = TRUE),
    power              = mean(significant,     na.rm = TRUE),
    .groups = 'drop'
  )
print("解析CI汇总统计：")
print(CI_Summary_Analytical)

# 保存解析CI模拟结果（新文件名，不覆盖Bootstrap结果）
write.csv(Simu, paste0(FolderLocation, "Simulation_AnalyticalCI_n", SampleSize, ".csv"), row.names=FALSE)
write.csv(CI_Summary_Analytical, paste0(FolderLocation, "CI_Summary_AnalyticalCI_n", SampleSize, ".csv"), row.names=FALSE)
print(paste0("完整结果已保存到：", FolderLocation, "Simulation_AnalyticalCI_n", SampleSize, ".csv"))
print(paste0("解析CI汇总已保存到：", FolderLocation, "CI_Summary_AnalyticalCI_n", SampleSize, ".csv"))

# ============================================================================
# 结果可视化
# ============================================================================

# 可选：读取之前保存的模拟结果（用于后期作图美化，无需重跑模拟）
# 取消下面的注释以加载已保存的结果
# SampleSize=100
# Simu <- read.csv(paste0(FolderLocation, "Simulation_AnalyticalCI_n", SampleSize, ".csv"))
# 如果需要加载CI汇总结果：
# CI_Summary <- read.csv(paste0(FolderLocation, "CI_Summary_AnalyticalCI_n", SampleSize, ".csv"))
Simu %>%
ggplot(aes(x = estITTc, linetype=type, color=type)) +
  geom_density(linewidth=0.5) +
  geom_vline(aes(xintercept=true_value), col="#7a7272") +
  #scale_linetype_manual(values = c("DRest" = "solid", "MatchImp" = "dashed", "WeightingS" = "dotted")) +
  guides(linetype = guide_legend(override.aes = list(linewidth = 1, fill = NA))) +
  labs(linetype="Type", color="Type", x="Principal type effect estimate", y="Density") +
  xlim(-0.5, 4)+
  theme_classic()+  
  theme(legend.position = "right",
        legend.direction = "vertical",  # 确保图例水平排列
        legend.box.just = "center",       # 图例水平居中
        plot.margin = margin(10, 10, 10, 20),
        legend.title = element_text(hjust = 0.5))  # 图例标题水平居中

ggsave(paste0(FolderLocation, "ITT_Estimate_Density_AnalyticalCI_n", SampleSize, ".pdf"),
       width = 8, height = 5)
print(paste0("密度图已保存到：", FolderLocation, "ITT_Estimate_Density_n", SampleSize, ".pdf"))
