# =============================================================================
# run_src.R —— 方式 A：原始程序版本（PS_Functions.R + PS_Sensitivity_Functions.R）
#
# 与 run_pkg.R 使用完全相同的输入、参数、网格、随机种子。
# 产出 out/src_*.rds，由 compare.R 逐元素比对。
#
# 注意：原始 TippingPointAnalysis 的参数顺序与包版不同，本脚本全部使用命名参数。
# =============================================================================
source("PS_Functions_src.R", encoding = "UTF-8")
source("PS_Sensitivity_src.R", encoding = "UTF-8")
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
  c_lo      = 0,
  c_hi      = min(ac_hat, nc_hat),
  range_lab = "0 <= c < min(ac_hat, nc_hat)"
)
saveRDS(margins, "out/src_margins.rds")
cat(sprintf("[src] ac_hat=%.10f nc_hat=%.10f p_treat=%.10f\n",
            ac_hat, nc_hat, margins$p_treat))

# ---- 1. 点估计：WeightingS 与 DRest -----------------------------------------
est_w <- EstimateEffects_flex(opt_ps_data, covariate_names = covariate_names,
                              estimators = "WeightingS", verbose = FALSE)
est_d <- EstimateEffects_flex(opt_ps_data, covariate_names = covariate_names,
                              estimators = "DRest",     verbose = FALSE)
saveRDS(list(WeightingS = est_w, DRest = est_d), "out/src_est.rds")
cat("[src] 点估计完成\n")

# ---- 2. 敏感分析网格 --------------------------------------------------------
max_c         <- min(ac_hat, nc_hat) * 0.9
c_prop_values <- seq(0.1, max_c, length.out = CPROP_N)
delta1_range  <- seq(-1, 1, length.out = GRID_N)
delta0_range  <- seq(-1, 1, length.out = GRID_N)

cat(sprintf("[src] 网格 %d 点 (c_prop x %d, delta1 x %d, delta0 x %d)\n",
            CPROP_N * GRID_N * GRID_N, CPROP_N, GRID_N, GRID_N))

t0 <- proc.time()[3]
sens <- TippingPointAnalysis(
  data             = opt_ps_data,
  c_prop           = c_prop_values,
  delta1_range     = delta1_range,
  delta0_range     = delta0_range,
  null_value       = 0,
  true_value       = NULL,
  estimator_type   = c("WeightingS", "DRest"),
  covariate_names  = covariate_names,
  ci_method        = "Analytical",
  BootstrapN       = 500,
  confidence_level = 0.95,
  parallel         = FALSE,
  n_cores          = NULL,
  chunk_size       = NULL,
  checkpoint_dir   = NULL
)
cat(sprintf("[src] 网格耗时 %.1f 秒, %d 行\n", proc.time()[3] - t0, nrow(sens)))
saveRDS(list(sens = sens, c_prop = c_prop_values,
             delta1 = delta1_range, delta0 = delta0_range), "out/src_sens.rds")

# ---- 3. Bootstrap CI（固定种子，验证抽样路径一致） --------------------------
set.seed(SEED)
boot <- CalculateBootstrapCI(
  data             = opt_ps_data,
  BootstrapN       = BOOT_N,
  confidence_level = 0.95,
  true_value       = 1.6,      # 原始默认值，包版默认 NULL
  null_value       = 0,
  estimators       = c("WeightingS", "DRest"),
  covariate_names  = covariate_names
)
saveRDS(boot, "out/src_boot.rds")
cat("[src] bootstrap 完成\n")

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
  d1 = 0, d0 = 0
)
saveRDS(gen, "out/src_gen.rds")
cat("[src] GenerateData 完成\n")

# ---- 5. 分布检验用大样本（不做逐行比对，只比矩） ----------------------------
set.seed(SEED + 1L)
gen_big <- GenerateData(
  SampleSize = 20000,
  beta0 = 1, beta1 = 0.5, beta2 = 1, beta1_2 = 0.5,
  beta3 = c(0.2, -0.1, 0.3),
  beta_a = c(0.1, 0.1, 0.1),
  beta_c = c(0.2, 0.2, 0.2),
  beta_d = c(-0.1, -0.1, -0.1),
  beta_n = c(0, 0, 0)
)
saveRDS(gen_big, "out/src_genbig.rds")
cat("[src] 大样本完成\n\n[src] ALL DONE\n")
