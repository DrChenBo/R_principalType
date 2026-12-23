# =============================================================================
# run_pkg.R —— 方式 B：安装好的 principalType 包
#
# 与 run_src.R 使用完全相同的输入、参数、网格、随机种子。
# 产出 out/pkg_*.rds，由 compare.R 逐元素比对。
#
# 关键设计：DRest 跑两档 p_treat
#   half —— 强制 p_treat = 0.5，用来对齐原始版硬编码的 Pr(Z=1) = 0.5
#   def  —— 默认 p_treat = NULL（即 mean(TrtA)），这是包的实际默认行为
# =============================================================================
suppressPackageStartupMessages(library(principalType))
source("prep_opt_data.R", encoding = "UTF-8")
dir.create("out", showWarnings = FALSE)

GRID_N  <- as.integer(Sys.getenv("GRID_N",  "7"))
CPROP_N <- as.integer(Sys.getenv("CPROP_N", "3"))
BOOT_N  <- as.integer(Sys.getenv("BOOT_N",  "50"))
SEED    <- 20261222L

# ---- 0. 观测边际与可行域 ----------------------------------------------------
ac_hat <- mean(opt_ps_data$S[opt_ps_data$TrtA == 1])
nc_hat <- 1 - mean(opt_ps_data$S[opt_ps_data$TrtA == 0])
margins <- list(
  n         = nrow(opt_ps_data),
  n_treat   = sum(opt_ps_data$TrtA == 1),
  p_treat   = mean(opt_ps_data$TrtA),
  ac_hat    = ac_hat,
  nc_hat    = nc_hat,
  c_lo      = max(0, ac_hat + nc_hat - 1),
  c_hi      = min(ac_hat, nc_hat),
  range_lab = "max(0, ac+nc-1) <= c <= min(ac_hat, nc_hat)"
)
saveRDS(margins, "out/pkg_margins.rds")
cat(sprintf("[pkg] ac_hat=%.10f nc_hat=%.10f p_treat=%.10f c_lo=%.10f\n",
            ac_hat, nc_hat, margins$p_treat, margins$c_lo))

# ---- 1. 点估计 --------------------------------------------------------------
est <- list(
  WeightingS      = EstimateEffects(opt_ps_data, covariate_names = covariate_names,
                                    estimators = "WeightingS", verbose = FALSE),
  DRest_half      = EstimateEffects(opt_ps_data, covariate_names = covariate_names,
                                    estimators = "DRest", p_treat = 0.5, verbose = FALSE),
  DRest_default   = EstimateEffects(opt_ps_data, covariate_names = covariate_names,
                                    estimators = "DRest", verbose = FALSE),
  DRest_ptreat    = EstimateEffects(opt_ps_data, covariate_names = covariate_names,
                                    estimators = "DRest",
                                    p_treat = margins$p_treat, verbose = FALSE)
)
saveRDS(est, "out/pkg_est.rds")
cat("[pkg] 点估计完成\n")

# ---- 2. 敏感分析网格：两档 p_treat ------------------------------------------
max_c         <- min(ac_hat, nc_hat) * 0.9
c_prop_values <- seq(0.1, max_c, length.out = CPROP_N)
delta1_range  <- seq(-1, 1, length.out = GRID_N)
delta0_range  <- seq(-1, 1, length.out = GRID_N)

cat(sprintf("[pkg] 网格 %d 点 x 2 档 p_treat\n", CPROP_N * GRID_N * GRID_N))

run_grid <- function(pt, tag) {
  t0 <- proc.time()[3]
  s <- TippingPointAnalysis(
    data             = opt_ps_data,
    covariate_names  = covariate_names,
    c_prop           = c_prop_values,
    delta1_range     = delta1_range,
    delta0_range     = delta0_range,
    null_value       = 0,
    true_value       = NULL,
    estimator_type   = c("WeightingS", "DRest"),
    p_treat          = pt,
    ci_method        = "Analytical",
    BootstrapN       = 500,
    confidence_level = 0.95,
    parallel         = FALSE,
    n_cores          = NULL,
    chunk_size       = NULL,
    checkpoint_dir   = NULL,
    verbose          = FALSE
  )
  cat(sprintf("[pkg] 网格 %s 耗时 %.1f 秒, %d 行\n", tag, proc.time()[3] - t0, nrow(s)))
  s
}

sens_half <- run_grid(0.5, "p_treat=0.5")
sens_def  <- run_grid(NULL, "p_treat=default")

saveRDS(list(sens = sens_half, c_prop = c_prop_values,
             delta1 = delta1_range, delta0 = delta0_range,
             p_treat = 0.5), "out/pkg_sens_half.rds")
saveRDS(list(sens = sens_def, c_prop = c_prop_values,
             delta1 = delta1_range, delta0 = delta0_range,
             p_treat = NULL), "out/pkg_sens_def.rds")

# ---- 3. Bootstrap CI（同一随机种子，p_treat 对齐 0.5） ----------------------
set.seed(SEED)
boot_half <- CalculateBootstrapCI(
  data             = opt_ps_data,
  covariate_names  = covariate_names,
  BootstrapN       = BOOT_N,
  confidence_level = 0.95,
  true_value       = 1.6,
  null_value       = 0,
  estimators       = c("WeightingS", "DRest"),
  p_treat          = 0.5
)
saveRDS(boot_half, "out/pkg_boot_half.rds")
cat("[pkg] bootstrap (p_treat=0.5) 完成\n")

# ---- 4. GenerateData（固定种子） --------------------------------------------
set.seed(SEED)
gen <- GenerateData(
  SampleSize = 200,
  beta0 = 1, beta1 = 0.5, beta2 = 1, beta1_2 = 0.5,
  beta3 = c(0.2, -0.1, 0.3),
  beta_a = c(0.1, 0.1, 0.1),
  beta_c = c(0.2, 0.2, 0.2),
  beta_d = c(-0.1, -0.1, -0.1),
  beta_n = c(0, 0, 0),
  d1 = 0, d0 = 0,
  p_treat = 0.5
)
saveRDS(gen, "out/pkg_gen.rds")
cat("[pkg] GenerateData 完成\n")

set.seed(SEED + 1L)
gen_big <- GenerateData(
  SampleSize = 20000,
  beta0 = 1, beta1 = 0.5, beta2 = 1, beta1_2 = 0.5,
  beta3 = c(0.2, -0.1, 0.3),
  beta_a = c(0.1, 0.1, 0.1),
  beta_c = c(0.2, 0.2, 0.2),
  beta_d = c(-0.1, -0.1, -0.1),
  beta_n = c(0, 0, 0),
  p_treat = 0.5
)
saveRDS(gen_big, "out/pkg_genbig.rds")
cat("[pkg] 大样本完成\n\n[pkg] ALL DONE\n")
