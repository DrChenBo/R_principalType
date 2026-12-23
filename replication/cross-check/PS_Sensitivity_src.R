# ============================================================================
# PS_Sensitivity_Functions.R - 敏感分析函数库
# ============================================================================
#
# 本文件包含Principal Stratification敏感分析的函数：
#   - TippingPointAnalysis: Tipping Point敏感分析
#   - PlotTippingPoint: 绘制敏感分析热力图
#
# 依赖：PS_Functions.R（需要先加载）
# 依赖包：tidyverse, ggplot2, doSNOW, foreach, parallel
# [交叉核对适配说明] 本副本仅做 3 处运行环境适配，方法代码零改动：
#   (1) 顶部包加载：原版对缺失包自动 install.packages（MatchIt/optmatch），
#       本机二者无法加载，改为只加载实际需要的包；
#   (2) source 目标改为同目录的 PS_Functions_src.R（即 PS_Functions.R 副本）；
#   (3) 并行 worker 的 .packages 去掉 MatchIt/optmatch。
# ============================================================================

# 加载必要的包
required_pkgs <- c("tidyverse","ggplot2","doSNOW","foreach","parallel")
for (pkg in required_pkgs) {
  if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
    stop("缺少依赖包: ", pkg)
  }
}

# 加载依赖的核心函数
# 使用更健壮的方法获取脚本目录
script_dir <- tryCatch({
  # 方法1: 尝试从source调用堆栈获取
  dirname(sys.frame(1)$ofile)
}, error = function(e) {
  # 方法2: 尝试使用rstudioapi（如果在RStudio中）
  tryCatch({
    if (requireNamespace("rstudioapi", quietly = TRUE)) {
      dirname(rstudioapi::getSourceEditorContext()$path)
    } else {
      NULL
    }
  }, error = function(e2) NULL)
})

# 如果以上方法都失败，使用当前工作目录
if (is.null(script_dir) || script_dir == "" || !dir.exists(script_dir)) {
  script_dir <- getwd()
  message("使用当前工作目录: ", script_dir)
}

source_file <- file.path(script_dir, "PS_Functions_src.R")
if (file.exists(source_file)) {
  source(source_file, encoding = "UTF-8")
  cat("已加载 PS_Functions.R\n")
} else {
  warning("未找到 PS_Functions.R，请确保该文件在同一目录下或当前工作目录中")
}

# ============================================================================
# TippingPointAnalysis: Tipping Point敏感分析函数
# ============================================================================
# 功能：对每个(δ₁, δ₀, c_prop)组合，在个体层面修正Y值后计算CI，
#       以CI是否包含null_value作为tipping point
# 参数：
#   data: 数据框（同EstimateEffects的输入格式）
#   c_prop: 假定的Complier比例（单值或向量）
#   delta1_range: δ₁的取值网格
#   delta0_range: δ₀的取值网格
#   null_value: tipping point阈值（默认0）
#   true_value: 真实效应值（用于计算覆盖率）
#   estimator_type: 估计量类型
#   ci_method: CI计算方法，"Analytical"（默认）或 "Bootstrap"
#              Analytical: 使用Hájek/EIF sandwich公式，速度快
#              Bootstrap: 使用重抽样，计算更慢但适用于小样本
#   BootstrapN: Bootstrap抽样次数（仅 ci_method="Bootstrap" 时生效，默认500）
#   confidence_level: 置信水平（默认0.95）
#   parallel: 是否并行计算（默认FALSE）
#   n_cores: 并行核数
# 返回：tidy数据框，含点估计、CI边界、CI_includes_0标记
# ============================================================================
TippingPointAnalysis <- function(
    data,
    c_prop,
    delta1_range     = seq(-3, 3, by = 0.5),
    delta0_range     = seq(-3, 3, by = 0.5),
    null_value       = 0,
    true_value       = NULL,
    estimator_type   = c("WeightingS", "DRest"),
    covariate_names  = NULL,
    ci_method        = "Analytical",   # "Analytical" 或 "Bootstrap"
    BootstrapN       = 500,
    confidence_level = 0.95,
    parallel         = FALSE,
    n_cores          = NULL,
    chunk_size       = NULL,   # 每块处理的网格点数，NULL表示不分块
    checkpoint_dir   = NULL,   # 中间结果保存目录；NULL时用临时目录并自动清理
    p_treat          = 0.5     # 设计分配概率 Pr(Z=1)，与 principalType 包一致
) {
  ci_method <- match.arg(ci_method, c("Analytical", "Bootstrap"))
  # 根据是否提供covariate_names选择估计函数
  estimate_fn <- function(d, ...) {
    if (is.null(covariate_names)) {
      EstimateEffects(d, p_treat = p_treat, confidence_level = confidence_level, ...)
    } else {
      EstimateEffects_flex(d, covariate_names = covariate_names, p_treat = p_treat,
                           confidence_level = confidence_level, ...)
    }
  }
  bootstrap_fn <- function(d, ...) {
    if (is.null(covariate_names)) {
      CalculateBootstrapCI(d, p_treat = p_treat, ...)
    } else {
      CalculateBootstrapCI(d, covariate_names = covariate_names, p_treat = p_treat, ...)
    }
  }
  # 步骤1：从数据估计 a+c 和 n+c 的比例
  ac_hat <- mean(data$S[data$TrtA == 1])        # Pr(S=1|Z=1) ≈ π_a + π_c
  nc_hat <- 1 - mean(data$S[data$TrtA == 0])    # Pr(S=0|Z=0) ≈ π_n + π_c

  # 步骤2：验证并过滤无效的 c_prop 值（不假设单调性，需保证四类主层比例均非负）
  c_lo <- max(0, ac_hat + nc_hat - 1)
  c_hi <- min(ac_hat, nc_hat)
  invalid_c <- c_prop[c_prop < c_lo | c_prop > c_hi]
  if (length(invalid_c) > 0) {
    warning(sprintf(
      "以下 c_prop 值无效（须满足 %.4f <= c_prop <= %.4f），已被排除：%s",
      c_lo, c_hi, paste(invalid_c, collapse = ", ")
    ))
    c_prop <- c_prop[c_prop >= c_lo & c_prop <= c_hi]
  }
  if (length(c_prop) == 0) stop("所有 c_prop 值均无效，分析终止。")

  # 步骤3：获取 naive 估计值和 CI（未修正，供对比）
  tv <- if (!is.null(true_value)) true_value else null_value
  naive_full <- estimate_fn(data, estimators = estimator_type)
  naive_est <- naive_full %>%
    select(type, naive_Y1c = estY1c, naive_Y0c = estY0c, naive_ITTc = estITTc)

  if (ci_method == "Bootstrap") {
    # Bootstrap CI：对原始数据重抽样计算 naive CI
    naive_ci <- bootstrap_fn(data, BootstrapN = BootstrapN,
                             confidence_level = confidence_level,
                             true_value = tv,
                             null_value = null_value,
                             estimators = estimator_type) %>%
      select(type, naive_CI_lower = CI_ITTc_lower, naive_CI_upper = CI_ITTc_upper)
  } else {
    # Analytical CI：直接从 estimate_fn 输出中提取（Hájek/EIF sandwich 公式）
    naive_ci <- naive_full %>%
      select(type, naive_CI_lower = CI_ITTc_lower, naive_CI_upper = CI_ITTc_upper)
  }

  # 步骤4：构建全组合网格
  grid <- expand.grid(c_prop = c_prop, delta1 = delta1_range, delta0 = delta0_range,
                      stringsAsFactors = FALSE)
  total_runs <- nrow(grid)
  if (ci_method == "Bootstrap") {
    message(sprintf(
      "Tipping Point 分析：%d 个网格点，使用 Bootstrap CI（%d 次重抽样），共 %d 次 CalculateBootstrapCI 调用",
      total_runs, BootstrapN, total_runs
    ))
  } else {
    message(sprintf(
      "Tipping Point 分析：%d 个网格点，使用解析 CI（Hájek/EIF sandwich），共 %d 次 EstimateEffects 调用",
      total_runs, total_runs
    ))
  }

  # 分块设置
  use_chunks <- !is.null(chunk_size) && chunk_size < total_runs
  if (use_chunks) {
    chunk_list <- split(1:total_runs, ceiling((1:total_runs) / chunk_size))
    n_chunks <- length(chunk_list)
    tmp_dir <- if (!is.null(checkpoint_dir)) {
      dir.create(checkpoint_dir, showWarnings = FALSE, recursive = TRUE)
      checkpoint_dir
    } else {
      td <- file.path(tempdir(), paste0("tipping_", format(Sys.time(), "%Y%m%d%H%M%S")))
      dir.create(td, showWarnings = FALSE)
      td
    }
    message(sprintf(
      "分块模式：共 %d 个网格点，分为 %d 块（每块最多 %d 个），中间结果保存至:\n  %s",
      total_runs, n_chunks, chunk_size, tmp_dir
    ))
  }

  # 单次运行函数：修正个体 Y 值 → 点估计 + CI
  run_one <- function(i) {
    cp <- grid$c_prop[i]
    d1 <- grid$delta1[i]
    d0 <- grid$delta0[i]

    a_over_ac <- (ac_hat - cp) / ac_hat   # a/(a+c)
    n_over_nc <- (nc_hat - cp) / nc_hat   # n/(n+c)

    # 个体层面修正 Y
    data_corrected <- data
    data_corrected$Y[data$TrtA == 1 & data$S == 1] <-
      data$Y[data$TrtA == 1 & data$S == 1] - a_over_ac * d1
    data_corrected$Y[data$TrtA == 0 & data$S == 0] <-
      data$Y[data$TrtA == 0 & data$S == 0] - n_over_nc * d0

    # 点估计
    point_est <- estimate_fn(data_corrected, estimators = estimator_type)

    if (ci_method == "Bootstrap") {
      # Bootstrap CI：对修正后数据重抽样
      ci_est <- bootstrap_fn(data_corrected,
                             BootstrapN = BootstrapN,
                             confidence_level = confidence_level,
                             true_value = tv,
                             null_value = null_value,
                             estimators = estimator_type)
      rm(data_corrected)
      # 用 Bootstrap CI 替换 Analytical CI
      result <- point_est %>%
        select(-CI_ITTc_lower, -CI_ITTc_upper, -p_value) %>%
        left_join(ci_est %>% select(type, CI_ITTc_lower, CI_ITTc_upper, p_value),
                  by = "type") %>%
        mutate(c_prop = cp, delta1 = d1, delta0 = d0,
               ac_hat = ac_hat, nc_hat = nc_hat,
               a_over_ac = a_over_ac, n_over_nc = n_over_nc)
    } else {
      # Analytical CI：已包含在 point_est 中
      rm(data_corrected)
      result <- point_est %>%
        mutate(c_prop = cp, delta1 = d1, delta0 = d0,
               ac_hat = ac_hat, nc_hat = nc_hat,
               a_over_ac = a_over_ac, n_over_nc = n_over_nc)
    }
    rm(point_est)
    result
  }

  # 时间格式化辅助函数
  fmt_time <- function(secs) {
    h <- floor(secs / 3600)
    m <- floor((secs %% 3600) / 60)
    s <- round(secs %% 60)
    if (h > 0) sprintf("%dh %dm %ds", h, m, s)
    else if (m > 0) sprintf("%dm %ds", m, s)
    else sprintf("%ds", s)
  }

  # 步骤5：并行或串行运行（支持分块以节省内存）

  global_start_time <- proc.time()[3]
  completed_runs <- 0

  # 捕获函数环境，供 clusterExport 使用
  fn_env <- environment()
  exported_vars <- c("EstimateEffects", "EstimateEffects_flex",
                     "ac_hat", "nc_hat", "grid", "data",
                     "estimator_type", "covariate_names",
                     "null_value", "tv", "run_one", "estimate_fn",
                     "ci_method")
  if (ci_method == "Bootstrap") {
    exported_vars <- c(exported_vars, "bootstrap_fn", "BootstrapN",
                       "confidence_level", "CalculateBootstrapCI")
  }

  if (parallel) {
    cores_use <- if (is.null(n_cores)) max(1, detectCores(logical = FALSE) - 2) else n_cores
    message(sprintf("使用 %d 个核心并行计算...", cores_use))
  }

  # 预生成各块随机种子：使用独立meta-seed，偏移量随机分布且间距足够大，避免L'Ecuyer-CMRG流重叠
  n_offsets <- if (use_chunks) n_chunks else 1L
  saved_rng <- if (exists(".Random.seed", envir = .GlobalEnv)) .GlobalEnv$.Random.seed else NULL
  set.seed(2026L * 997L + 113L)  # meta-seed：与主分析seed不同但可复现
  chunk_seeds <- sort(sample.int(n = 2e8L, size = n_offsets, replace = FALSE))
  # 立即恢复主进程RNG状态，不干扰后续随机数生成
  if (!is.null(saved_rng)) assign(".Random.seed", saved_rng, envir = .GlobalEnv) else {
    if (exists(".Random.seed", envir = .GlobalEnv)) rm(".Random.seed", envir = .GlobalEnv)
  }

  # 串行处理一组索引
  run_serial <- function(indices) {
    res_list <- vector("list", length(indices))
    for (j in seq_along(indices)) {
      i <- indices[j]
      res_list[[j]] <- run_one(i)
      gc(FALSE)
      completed_runs <<- completed_runs + 1
      elapsed <- proc.time()[3] - global_start_time
      remaining <- if (completed_runs < total_runs) elapsed / completed_runs * (total_runs - completed_runs) else 0
      pct <- round(completed_runs / total_runs * 100)
      cat(sprintf("\r  %3d%%  已用: %s  |  预计剩余: %s   ",
                  pct, fmt_time(elapsed), fmt_time(remaining)))
      flush.console()
    }
    df <- bind_rows(res_list)
    rm(res_list); gc(FALSE)
    df
  }

  # 并行处理一组索引（每次调用均新建并销毁cluster，OS彻底回收worker内存）
  run_parallel <- function(indices, iseed) {
    cl <- makeCluster(cores_use)
    on.exit({ stopCluster(cl); gc() }, add = TRUE)  # 正常/异常退出均销毁cluster
    registerDoSNOW(cl)
    clusterSetRNGStream(cl, iseed = iseed)
    clusterExport(cl, exported_vars, envir = fn_env)

    progress_fn <- function(n_done) {
      g_done <- completed_runs + n_done
      elapsed <- proc.time()[3] - global_start_time
      remaining <- if (g_done < total_runs) elapsed / g_done * (total_runs - g_done) else 0
      pct <- round(g_done / total_runs * 100)
      cat(sprintf("\r  %3d%%  已用: %s  |  预计剩余: %s   ",
                  pct, fmt_time(elapsed), fmt_time(remaining)))
      flush.console()
    }
    result <- foreach(
      i = indices, .combine = rbind,
      .options.snow = list(progress = progress_fn),
      .packages = c("tidyverse", "ggplot2", "doSNOW", "foreach")
    ) %dopar% {
      run_one(i)
    }
    completed_runs <<- completed_runs + length(indices)
    cat("\n")
    result
    # on.exit: stopCluster → worker进程被OS杀掉，内存彻底释放
  }

  # 分块执行或整体执行
  if (use_chunks) {
    chunk_files <- character(n_chunks)
    for (ci in seq_along(chunk_list)) {
      message(sprintf("\n[分块 %d/%d] 处理网格点 #%d ~ #%d （seed=%d）...",
                      ci, n_chunks,
                      min(chunk_list[[ci]]), max(chunk_list[[ci]]),
                      chunk_seeds[ci]))
      if (parallel) {
        chunk_df <- run_parallel(chunk_list[[ci]], iseed = chunk_seeds[ci])
        # run_parallel 返回时 on.exit 已销毁cluster，worker内存被OS回收
      } else {
        chunk_df <- run_serial(chunk_list[[ci]])
      }
      chunk_file <- file.path(tmp_dir, sprintf("chunk_%04d.rds", ci))
      saveRDS(chunk_df, chunk_file)
      chunk_files[ci] <- chunk_file
      rm(chunk_df); gc()
      message(sprintf("  [分块 %d/%d] 完成，已保存到 %s，worker进程已销毁",
                      ci, n_chunks, chunk_file))
    }
    message("合并所有分块结果...")
    results <- bind_rows(lapply(chunk_files, readRDS))
    if (is.null(checkpoint_dir)) {
      file.remove(chunk_files)
    }
  } else {
    # 不分块：cluster只创建一次（on.exit负责销毁）
    if (parallel) {
      results <- run_parallel(1:total_runs, iseed = chunk_seeds[1])
    } else {
      results <- run_serial(1:total_runs)
      cat("\n")
    }
  }

  # 步骤6：合并 naive 信息，添加 tipping point 标记
  results <- results %>%
    left_join(naive_est, by = "type") %>%
    left_join(naive_ci, by = "type") %>%
    mutate(
      # CI 是否包含 null_value（即效应不再显著）→ 这就是 tipping point
      CI_includes_0 = (CI_ITTc_lower <= null_value) & (CI_ITTc_upper >= null_value),
      is_tipped = CI_includes_0
    )

  # 将分析参数附为属性，供绘图函数读取
  attr(results, "CI_method") <- ci_method
  attr(results, "confidence_level") <- confidence_level
  attr(results, "true_value") <- tv
  if (ci_method == "Bootstrap") {
    attr(results, "BootstrapN") <- BootstrapN
  }

  return(results)
}

# ============================================================================
# PlotTippingPoint: 绘制Tipping Point敏感分析热力图
# ============================================================================
# 功能：绘制tipping point敏感分析热力图
#       热力图颜色 = 修正后ITTc与true_value的距离（越近越浅）
#       黑色实线 = 统计显著性边界（CI不包含null_value的区域）
# 参数：
#   sensitivity_results: TippingPointAnalysis的返回值
#   select_type: 展示哪种估计量（默认"DRest"）
#   select_c_prop: 展示哪个c_prop值（默认取最小值）
#   show_sig_boundary: 是否用实线圈出统计显著区域（默认TRUE）
#   facet_var: 分面变量："type"、"c_prop"或NULL
# 返回：ggplot对象
# ============================================================================
PlotTippingPoint <- function(
    sensitivity_results,
    select_type       = "DRest",
    select_c_prop     = NULL,
    show_sig_boundary = TRUE,
    facet_var         = NULL
) {
  # 先从原始输入提取属性（dplyr操作会丢失attributes）
  ci_method  <- attr(sensitivity_results, "CI_method")
  if (is.null(ci_method)) ci_method <- "Unknown"
  boot_n     <- attr(sensitivity_results, "BootstrapN")
  if (is.null(boot_n)) boot_n <- "—"
  ci_level   <- attr(sensitivity_results, "confidence_level")
  if (is.null(ci_level)) ci_level <- "—"
  true_val   <- attr(sensitivity_results, "true_value")

  plot_data <- sensitivity_results %>%
    filter(type %in% select_type)

  if (is.null(select_c_prop)) {
    select_c_prop <- sort(unique(plot_data$c_prop))[1]
  }
  plot_data <- filter(plot_data, c_prop %in% select_c_prop)

  naive_ITTc_val <- mean(plot_data$naive_ITTc, na.rm = TRUE)

  # 计算修正后ITTc与naive估计值的距离（偏移量）
  plot_data$dist_from_naive <- plot_data$estITTc - naive_ITTc_val

  # 用于统计显著性边界的连续变量
  # naive_ITTc > 0 时，CI_ITTc_lower 越过 0 即不显著 → 对 lower 画等高线
  # naive_ITTc < 0 时，CI_ITTc_upper 越过 0 即不显著 → 对 upper 画等高线
  if (naive_ITTc_val >= 0) {
    plot_data$ci_boundary <- plot_data$CI_ITTc_lower
  } else {
    plot_data$ci_boundary <- plot_data$CI_ITTc_upper
  }

  p <- ggplot(plot_data, aes(x = delta1, y = delta0)) +
    # 热力图：距离naive估计值的偏移（0 = 与未修正估计相同）
    geom_tile(aes(fill = dist_from_naive)) +
    scale_fill_gradient2(
      low      = "#2166ac",
      mid      = "#f0e442",
      high     = "#b2182b",
      midpoint = 0,
      name     = "Deviation from \n point estimate " #sprintf("ITTc − %.2f", naive_ITTc_val)
    ) +
    labs(
      x = expression(delta[1] == E*"["*Y[1*a]*"]" - E*"["*Y[1*c]*"]"),
      y = expression(delta[0] == E*"["*Y[0*n]*"]" - E*"["*Y[0*c]*"]")
      #,
      #title    = "Tipping Point Sensitive Analysis (Based on Bootstrap CI)",
      #subtitle = sprintf(
      #  "Estimator: %s  |  c_prop: %s  |  naive ITTc: %.3f  |  Bootstrap N: %s  |  CI level: %s",
      #  paste(select_type, collapse = ", "),
      #  paste(sprintf("%.3f", select_c_prop), collapse = ", "),
      #  naive_ITTc_val,
      #  boot_n,
      #  ci_level
      #)
    ) +
    theme_bw(base_size = 12)

  if (show_sig_boundary) {
    # 黑色实线：统计显著性边界（CI边界 = 0的等高线）
    # 只在数据跨越0时绘制
    if (min(plot_data$ci_boundary, na.rm = TRUE) < 0 &&
        max(plot_data$ci_boundary, na.rm = TRUE) > 0) {
      p <- p + geom_contour(
        aes(z = ci_boundary),
        breaks    = 0,
        color     = "black",
        linetype  = "solid",
        linewidth = 0.8
      )
    }
  }
  # 灰色虚线：点估计方向翻转界值（estITTc = 0的等高线）
  # 只在数据跨越0时绘制
  if (min(plot_data$estITTc, na.rm = TRUE) < 0 &&
      max(plot_data$estITTc, na.rm = TRUE) > 0) {
    p <- p + geom_contour(
      aes(z = estITTc),
      breaks    = 0,
      color     = "grey30",
      linetype  = "dashed",
      linewidth = 0.6
    )
  }

  if (!is.null(facet_var)) {
    if (facet_var == "type") {
      p <- p + facet_wrap(~type)
    } else if (facet_var == "c_prop") {
      # 自定义labeller：c_prop保留3位小数
      c_prop_labeller <- function(value) {
        sprintf("c_prop: %.3f", as.numeric(value))
      }
      p <- p + facet_wrap(~c_prop, labeller = labeller(c_prop = c_prop_labeller))
    }
  }

  return(p)
}

cat("PS_Sensitivity_Functions.R 加载完成\n")
cat("可用函数: TippingPointAnalysis, PlotTippingPoint\n")


