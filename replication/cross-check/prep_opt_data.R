# =============================================================================
# prep_opt_data.R
# OPT 数据集准备（两种方式共用同一份输入）
# 来源：OPT数据分析_CZ.R 第 21-132 行原样抽取，仅删除 source() 一行
# 产出：opt_ps_data（完整案例）、covariate_names
# =============================================================================
library(medicaldata)
library(tidyverse)
suppressPackageStartupMessages({
  if (requireNamespace("MatchIt", quietly = TRUE)) library(MatchIt)
  if (requireNamespace("optmatch", quietly = TRUE)) library(optmatch)
})

data(opt)

# 数据准备段：从 OPT数据分析_CZ.R 第 21-132 行原样抽取，
# 仅删除 source("PS_Functions.R")，保证两种方式输入完全相同。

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
