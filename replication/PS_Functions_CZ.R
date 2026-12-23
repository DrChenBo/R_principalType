# ============================================================================
# PS_Functions.R - Principal Stratification 核心函数库
# ============================================================================
#
# 本文件包含Principal Stratification分析的核心函数：
#   - GenerateData: 生成模拟数据
#   - EstimateEffects: 效应估计（固定3个协变量X1, X2, X3）
#   - EstimateEffects_flex: 灵活版本效应估计（支持任意协变量）
#   - CalculateBootstrapCI: Bootstrap置信区间计算
#
# 依赖包：tidyverse, MatchIt, optmatch, foreach
# ============================================================================

# 加载必要的包
library(tidyverse)
if (requireNamespace("MatchIt", quietly = TRUE)) library(MatchIt)
if (requireNamespace("optmatch", quietly = TRUE)) library(optmatch)
library(foreach)

# ============================================================================
# GenerateData: 数据生成函数
# ============================================================================
# 参数：
#   SampleSize: 样本量
#   beta0, beta1, beta2, beta1_2, beta3: 结局模型参数
#   beta_a, beta_c, beta_d, beta_n: 主层类型概率模型参数
#   d1: always-taker在处理组中的额外效应（默认0，假设满足）
#   d0: never-taker在对照组中的额外效应（默认0，假设满足）
# ============================================================================
GenerateData <- function(SampleSize, beta0, beta1, beta2, beta1_2, beta3,
                         beta_a, beta_c, beta_d, beta_n, d1 = 0, d0 = 0){
  X1 <- rnorm(SampleSize, mean = 2, sd = 1)
  X2 <- rnorm(SampleSize, mean = -2, sd = 1)
  X3 <- rbinom(SampleSize, size = 1, prob = 0.75)
  X <- cbind(X1, X2, X3)

  linear_a <- X %*% beta_a
  linear_c <- X %*% beta_c
  linear_d <- X %*% beta_d
  linear_n <- X %*% beta_n

  exp_a <- exp(linear_a)
  exp_c <- exp(linear_c)
  exp_d <- exp(linear_d)
  exp_n <- exp(linear_n)
  sum_exp <- exp_a + exp_c + exp_d + exp_n

  prob_a <- exp_a / sum_exp
  prob_c <- exp_c / sum_exp
  prob_d <- exp_d / sum_exp
  prob_n <- exp_n / sum_exp

  U <- rep(NA, SampleSize)
  for (i in 1:SampleSize) {
    U[i] <- sample(c("a", "c", "d", "n"), 1,
                  prob = c(prob_a[i], prob_c[i], prob_d[i], prob_n[i]))
  }

  Z <- sample(c(rep(1, SampleSize/2), rep(0, SampleSize/2)))
  S_Z <- rep(NA, SampleSize)
  for (i in 1:SampleSize) {
    if (U[i] == "a") {
      S_Z[i] <- 1
    } else if (U[i] == "c") {
      S_Z[i] <- Z[i]
    } else if (U[i] == "d") {
      S_Z[i] <- 1 - Z[i]
    } else if (U[i] == "n") {
      S_Z[i] <- 0
    }
  }

  epsilon <- rnorm(SampleSize, mean = 0, sd = 1)
  Y <- beta0 + beta1*Z + beta2*S_Z + beta1_2*Z*S_Z + X %*% beta3 + epsilon

  # 假设不满足时的修正：
  # d1: always-taker在处理组中的额外效应 (TrtA=1 且 U='a')
  # d0: never-taker在对照组中的额外效应 (TrtA=0 且 U='n')
  Y <- Y + d1 * Z * (U == 'a') + d0 * (1 - Z) * (U == 'n')

  data.frame(
    X1 = X1,
    X2 = X2,
    X3 = X3,
    TrtA = as.numeric(Z),
    U = U,
    S = as.numeric(S_Z),
    Y = Y
  )
}

# ============================================================================
# EstimateEffects: 效应估计函数（固定3个协变量）
# ============================================================================
EstimateEffects <- function(data, estimators = "WeightingS", p_treat = 0.5, confidence_level = 0.95){
  available_estimators <- c("WeightingS", "MatchImp", "GLM model", "DRest")
  if (length(estimators) == 0) {
    stop("estimators参数至少包含一种估计类型")
  }
  if (!all(estimators %in% available_estimators)) {
    invalid <- estimators[!estimators %in% available_estimators]
    stop(sprintf("无法识别的估计类型: %s", paste(invalid, collapse = ", ")))
  }
  estimators <- unique(estimators)

  data$S <- as.numeric(data$S)
  data$TrtA <- as.numeric(data$TrtA)
  if (any(is.na(data$S)) || any(is.na(data$TrtA))) {
    stop("S或TrtA变量包含缺失值")
  }
  if (!all(data$S %in% c(0, 1))) {
    stop("S变量不是二值变量")
  }
  if (!all(data$TrtA %in% c(0, 1))) {
    stop("TrtA变量不是二值变量")
  }

  needs_s_model <- any(estimators %in% c("WeightingS", "DRest"))
  needs_matching <- "MatchImp" %in% estimators
  needs_y_model <- any(estimators %in% c("GLM model", "DRest"))

  if (needs_s_model) {
    # 抑制警告并添加错误处理
    SxGfit_model <- suppressWarnings(
      tryCatch(
        glm(S ~ TrtA * (X1 + X2 + X3), family = binomial(link = 'logit'), data = data),
        error = function(e) {
          # 如果模型拟合失败，使用简化模型
          glm(S ~ TrtA + X1 + X2 + X3, family = binomial(link = 'logit'), data = data)
        }
      )
    )
    predic_S1c <- mutate(data, TrtA = 1)
    predic_S0c <- mutate(data, TrtA = 0)
    PoS1 <- mean(data$S[data$TrtA == 1])
    PoS0 <- 1 - mean(data$S[data$TrtA == 0])
    # 抑制预测时的警告
    data <- suppressWarnings(
      mutate(
        data,
        Pred_Sx1 = predict(SxGfit_model, type = 'response', newdata = predic_S1c),
        Pred_Sx0 = 1 - predict(SxGfit_model, type = 'response', newdata = predic_S0c),
        # 防止极端概率值导致的无穷大权重
        Pred_Sx1 = pmax(pmin(Pred_Sx1, 0.999), 0.001),
        Pred_Sx0 = pmax(pmin(Pred_Sx0, 0.999), 0.001),
        WeightS = case_when(
          TrtA == 1 & S == 1 ~ PoS1 / Pred_Sx1,
          TrtA == 0 & S == 0 ~ PoS0 / Pred_Sx0
        )
      )
    )
  }

  if (needs_matching) {
    SimData_MatchImp_T1 <- tryCatch({
      matchT1 <- matchit(S ~ X1 + X2 + X3, data = data[data$TrtA == 1, ], distance = 'glm', method = 'nearest', estimand = 'ATC')
      T1S0Y_imp <- match.data(matchT1) %>%
        filter(S == 1) %>%
        group_by(subclass) %>%
        summarise(S = 0, Yimp = mean(Y), .groups = 'drop')
      left_join(match.data(matchT1), T1S0Y_imp, by = c('S', 'subclass')) %>%
        mutate(Y = if_else(S == 1, Y, Yimp))
    }, error = function(e) {
      data[data$TrtA == 1, ] %>% 
        mutate(Y = NA_real_)
    })

    SimData_MatchImp_T0 <- tryCatch({
      matchT0 <- matchit(S ~ X1 + X2 + X3, data = data[data$TrtA == 0, ], distance = 'glm', method = 'nearest', estimand = 'ATT')
      T0S1Y_imp <- match.data(matchT0) %>%
        filter(S == 0) %>%
        group_by(subclass) %>%
        summarise(S = 1, Yimp = mean(Y), .groups = 'drop')
      left_join(match.data(matchT0), T0S1Y_imp, by = c('S', 'subclass')) %>%
        mutate(Y = if_else(S == 0, Y, Yimp))
    }, error = function(e) {
      data[data$TrtA == 0, ] %>%
        mutate(Y = NA_real_)
    })
  }

  if (needs_y_model) {
    Y_model_fit <- glm(Y ~ TrtA + S + TrtA:S + X1 + X2 + X3, data = data)
    Y_model <- coefficients(Y_model_fit)
    predic_1c <- data %>% mutate(TrtA = 1, S = 1)
    predic_0c <- data %>% mutate(TrtA = 0, S = 0)
    data <- mutate(
      data,
      Y1c_pred = predict(Y_model_fit, newdata = predic_1c),
      Y0c_pred = predict(Y_model_fit, newdata = predic_0c)
    )
    if ('DRest' %in% estimators) {
      if (!needs_s_model) {
        stop('DRest估计需要加权模型支持')
      }
      data <- mutate(
        data,
        Y1c_DR = Y1c_pred + (TrtA == 1 & S == 1) / (Pred_Sx1 * p_treat) * (Y - Y1c_pred),
        Y0c_DR = Y0c_pred + (TrtA == 0 & S == 0) / (Pred_Sx0 * (1 - p_treat)) * (Y - Y0c_pred)
      )
    }
  }

  if (!is.numeric(confidence_level) || length(confidence_level) != 1 ||
      !is.finite(confidence_level) || confidence_level <= 0 || confidence_level >= 1) {
    stop("confidence_level必须是严格介于0和1之间的单个数值")
  }
  z_crit <- stats::qnorm(1 - (1 - confidence_level) / 2)

  build_row <- function(estimator) {
    switch(
      estimator,
      'WeightingS' = {
        if (!needs_s_model) stop('WeightingS估计尚未计算')
        # 旧算法：mean(Y * w)，分子 PoS 为常数时等价于 PoS * mean(Y/Pred_Sx)，非标准加权均值
        # estY1c <- mean((data$Y * data$WeightS)[data$TrtA == 1 & data$S == 1])
        # estY0c <- mean((data$Y * data$WeightS)[data$TrtA == 0 & data$S == 0])
        # 新算法：Horvitz-Thompson 加权均值 sum(Y*w)/sum(w)
        w1 <- data$WeightS[data$TrtA == 1 & data$S == 1]
        w0 <- data$WeightS[data$TrtA == 0 & data$S == 0]
        y1 <- data$Y[data$TrtA == 1 & data$S == 1]
        y0 <- data$Y[data$TrtA == 0 & data$S == 0]
        estY1c  <- sum(y1 * w1) / sum(w1)
        estY0c  <- sum(y0 * w0) / sum(w0)
        estITTc <- estY1c - estY0c
        # 方法一：Hájek sandwich 方差（权重视为已知常数）
        V_Y1c   <- sum(w1^2 * (y1 - estY1c)^2) / sum(w1)^2
        V_Y0c   <- sum(w0^2 * (y0 - estY0c)^2) / sum(w0)^2
        se_Y1c  <- sqrt(V_Y1c)
        se_Y0c  <- sqrt(V_Y0c)
        se_ITTc <- sqrt(V_Y1c + V_Y0c)
        z_stat  <- estITTc / se_ITTc
        tibble(
          type          = 'WeightingS',
          estY1c        = estY1c,
          se_Y1c        = se_Y1c,
          CI_Y1c_lower  = estY1c - z_crit * se_Y1c,
          CI_Y1c_upper  = estY1c + z_crit * se_Y1c,
          estY0c        = estY0c,
          se_Y0c        = se_Y0c,
          CI_Y0c_lower  = estY0c - z_crit * se_Y0c,
          CI_Y0c_upper  = estY0c + z_crit * se_Y0c,
          estITTc       = estITTc,
          se_ITTc       = se_ITTc,
          CI_ITTc_lower = estITTc - z_crit * se_ITTc,
          CI_ITTc_upper = estITTc + z_crit * se_ITTc,
          p_value       = 2 * pnorm(-abs(z_stat))
        )
      },
      'MatchImp' = {
        if (!needs_matching) stop('MatchImp估计尚未计算')
        tibble(
          type = 'MatchImp',
          estY1c = mean(SimData_MatchImp_T1$Y),
          estY0c = mean(SimData_MatchImp_T0$Y),
          estITTc = estY1c - estY0c
        )
      },
      'GLM model' = {
        if (!needs_y_model) stop('GLM model估计尚未计算')
        estY1c <- sum(Y_model)
        estY0c <- sum(Y_model[-c(2, 3, 7)])
        tibble(type = 'GLM model', estY1c = estY1c, estY0c = estY0c, estITTc = estY1c - estY0c)
      },
      'DRest' = {
        if (!needs_y_model || !needs_s_model) stop('DRest估计需要加权和结果模型')
        phi_1c  <- data$Y1c_DR
        phi_0c  <- data$Y0c_DR
        n       <- nrow(data)
        estY1c  <- mean(phi_1c)
        estY0c  <- mean(phi_0c)
        estITTc <- estY1c - estY0c
        # EIF Sandwich 方差（含 Bessel 自由度校正）：ITTc 用联合影响函数，不能简单相加
        V_Y1c   <- sum((phi_1c - estY1c)^2) / (n * (n - 1))
        V_Y0c   <- sum((phi_0c - estY0c)^2) / (n * (n - 1))
        V_ITTc  <- sum(((phi_1c - estY1c) - (phi_0c - estY0c))^2) / (n * (n - 1))
        se_Y1c  <- sqrt(V_Y1c)
        se_Y0c  <- sqrt(V_Y0c)
        se_ITTc <- sqrt(V_ITTc)
        z_stat  <- estITTc / se_ITTc
        tibble(
          type          = 'DRest',
          estY1c        = estY1c,
          se_Y1c        = se_Y1c,
          CI_Y1c_lower  = estY1c - z_crit * se_Y1c,
          CI_Y1c_upper  = estY1c + z_crit * se_Y1c,
          estY0c        = estY0c,
          se_Y0c        = se_Y0c,
          CI_Y0c_lower  = estY0c - z_crit * se_Y0c,
          CI_Y0c_upper  = estY0c + z_crit * se_Y0c,
          estITTc       = estITTc,
          se_ITTc       = se_ITTc,
          CI_ITTc_lower = estITTc - z_crit * se_ITTc,
          CI_ITTc_upper = estITTc + z_crit * se_ITTc,
          p_value       = 2 * pnorm(-abs(z_stat))
        )
      }
    )
  }

  rows <- lapply(estimators, build_row)
  bind_rows(rows)
}

# ============================================================================
# EstimateEffects_flex: 支持任意协变量的灵活版本
# ============================================================================
EstimateEffects_flex <- function(data, covariate_names, estimators = c("WeightingS", "MatchImp", "GLM model", "DRest"), verbose = FALSE, p_treat = 0.5, confidence_level = 0.95) {

  # 参数验证
  available_estimators <- c("WeightingS", "MatchImp", "GLM model", "DRest")
  if (length(estimators) == 0) {
    stop("estimators参数至少包含一种估计类型")
  }
  if (!all(estimators %in% available_estimators)) {
    invalid <- estimators[!estimators %in% available_estimators]
    stop(sprintf("无法识别的估计类型: %s", paste(invalid, collapse = ", ")))
  }
  estimators <- unique(estimators)

  # 检查必需列
  required_cols <- c("TrtA", "S", "Y", covariate_names)
  missing_cols <- setdiff(required_cols, names(data))
  if (length(missing_cols) > 0) {
    stop(sprintf("数据缺少必需列: %s", paste(missing_cols, collapse = ", ")))
  }

  # 数据验证
  data$S <- as.numeric(data$S)
  data$TrtA <- as.numeric(data$TrtA)
  if (any(is.na(data$S)) || any(is.na(data$TrtA))) {
    stop("S或TrtA变量包含缺失值")
  }
  if (!all(data$S %in% c(0, 1))) {
    stop("S变量不是二值变量")
  }
  if (!all(data$TrtA %in% c(0, 1))) {
    stop("TrtA变量不是二值变量")
  }

  # 确定需要哪些模型
  needs_s_model <- any(estimators %in% c("WeightingS", "DRest"))
  needs_matching <- "MatchImp" %in% estimators
  needs_y_model <- any(estimators %in% c("GLM model", "DRest"))

  # 构建公式
  cov_formula_str <- paste(covariate_names, collapse = " + ")

  # 倾向性评分模型（S模型）
  if (needs_s_model) {
    if (verbose) cat("\n[诊断] 拟合倾向性评分模型 (S模型)...\n")
    s_formula <- as.formula(paste0("S ~ TrtA * (", cov_formula_str, ")"))
    if (verbose) cat("[诊断] 模型公式:", deparse(s_formula), "\n")

    # 抑制警告并添加错误处理
    SxGfit_model <- suppressWarnings(
      tryCatch(
        glm(s_formula, family = binomial(link = 'logit'), data = data),
        error = function(e) {
          # 如果模型拟合失败，使用简化模型
          simple_s_formula <- as.formula(paste0("S ~ TrtA + ", cov_formula_str))
          if (verbose) cat("[警告] 模型拟合失败，使用简化模型:\n")
          if (verbose) cat("[诊断] 简化模型公式:", deparse(simple_s_formula), "\n")
          glm(simple_s_formula, family = binomial(link = 'logit'), data = data)
        }
      )
    )

    # 检查模型系数中的NA（表示共线性）
    if (verbose) {
      na_coefs <- names(coef(SxGfit_model))[is.na(coef(SxGfit_model))]
      if (length(na_coefs) > 0) {
        cat("[警告] S模型中以下系数因共线性被设为NA:\n")
        cat("  ", paste(na_coefs, collapse = ", "), "\n")
      } else {
        cat("[诊断] S模型所有系数均可估计\n")
      }
    }

    predic_S1c <- mutate(data, TrtA = 1)
    predic_S0c <- mutate(data, TrtA = 0)
    PoS1 <- mean(data$S[data$TrtA == 1])
    PoS0 <- 1 - mean(data$S[data$TrtA == 0])

    # 抑制预测时的警告
    data <- suppressWarnings(
      mutate(
        data,
        Pred_Sx1 = predict(SxGfit_model, type = 'response', newdata = predic_S1c),
        Pred_Sx0 = 1 - predict(SxGfit_model, type = 'response', newdata = predic_S0c),
        # 防止极端概率值导致的无穷大权重
        Pred_Sx1 = pmax(pmin(Pred_Sx1, 0.999), 0.001),
        Pred_Sx0 = pmax(pmin(Pred_Sx0, 0.999), 0.001),
        WeightS = case_when(
          TrtA == 1 & S == 1 ~ PoS1 / Pred_Sx1,
          TrtA == 0 & S == 0 ~ PoS0 / Pred_Sx0
        )
      )
    )
    if (verbose) cat("[诊断] S模型拟合完成\n")
  }

  # 匹配插补
  if (needs_matching) {
    match_formula <- as.formula(paste0("S ~ ", cov_formula_str))

    SimData_MatchImp_T1 <- tryCatch({
      matchT1 <- matchit(match_formula, data = data[data$TrtA == 1, ],
                        distance = 'glm', method = 'nearest', estimand = 'ATC')
      T1S0Y_imp <- match.data(matchT1) %>%
        filter(S == 1) %>%
        group_by(subclass) %>%
        summarise(S = 0, Yimp = mean(Y), .groups = 'drop')
      left_join(match.data(matchT1), T1S0Y_imp, by = c('S', 'subclass')) %>%
        mutate(Y = if_else(S == 1, Y, Yimp))
    }, error = function(e) {
      data[data$TrtA == 1, ] %>%
        mutate(Y = NA_real_)
    })

    SimData_MatchImp_T0 <- tryCatch({
      matchT0 <- matchit(match_formula, data = data[data$TrtA == 0, ],
                        distance = 'glm', method = 'nearest', estimand = 'ATT')
      T0S1Y_imp <- match.data(matchT0) %>%
        filter(S == 0) %>%
        group_by(subclass) %>%
        summarise(S = 1, Yimp = mean(Y), .groups = 'drop')
      left_join(match.data(matchT0), T0S1Y_imp, by = c('S', 'subclass')) %>%
        mutate(Y = if_else(S == 0, Y, Yimp))
    }, error = function(e) {
      data[data$TrtA == 0, ] %>%
        mutate(Y = NA_real_)
    })
  }

  # 结局模型（Y模型）
  if (needs_y_model) {
    if (verbose) cat("\n[诊断] 拟合结局模型 (Y模型)...\n")
    y_formula <- as.formula(paste0("Y ~ TrtA + S + TrtA:S + ", cov_formula_str))
    if (verbose) cat("[诊断] 模型公式:", deparse(y_formula), "\n")

    Y_model_fit <- glm(y_formula, data = data)
    Y_model <- coefficients(Y_model_fit)

    # 检查模型系数中的NA
    if (verbose) {
      na_coefs <- names(Y_model)[is.na(Y_model)]
      if (length(na_coefs) > 0) {
        cat("[警告] Y模型中以下系数因共线性被设为NA:\n")
        cat("  ", paste(na_coefs, collapse = ", "), "\n")
      } else {
        cat("[诊断] Y模型所有系数均可估计\n")
      }
    }

    predic_1c <- data %>% mutate(TrtA = 1, S = 1)
    predic_0c <- data %>% mutate(TrtA = 0, S = 0)

    data <- mutate(
      data,
      Y1c_pred = predict(Y_model_fit, newdata = predic_1c),
      Y0c_pred = predict(Y_model_fit, newdata = predic_0c)
    )
    if (verbose) cat("[诊断] Y模型拟合完成\n")

    # 双重稳健估计
    if ('DRest' %in% estimators) {
      if (!needs_s_model) {
        stop('DRest估计需要加权模型支持')
      }
      data <- mutate(
        data,
        Y1c_DR = Y1c_pred + (TrtA == 1 & S == 1) / (Pred_Sx1 * p_treat) * (Y - Y1c_pred),
        Y0c_DR = Y0c_pred + (TrtA == 0 & S == 0) / (Pred_Sx0 * (1 - p_treat)) * (Y - Y0c_pred)
      )
    }
  }

  # 构建结果
  if (!is.numeric(confidence_level) || length(confidence_level) != 1 ||
      !is.finite(confidence_level) || confidence_level <= 0 || confidence_level >= 1) {
    stop("confidence_level必须是严格介于0和1之间的单个数值")
  }
  z_crit <- stats::qnorm(1 - (1 - confidence_level) / 2)

  build_row <- function(estimator) {
    switch(
      estimator,
      'WeightingS' = {
        if (!needs_s_model) stop('WeightingS估计尚未计算')
        # 旧算法：mean(Y * w)，分子 PoS 为常数时等价于 PoS * mean(Y/Pred_Sx)，非标准加权均值
        # estY1c <- mean((data$Y * data$WeightS)[data$TrtA == 1 & data$S == 1])
        # estY0c <- mean((data$Y * data$WeightS)[data$TrtA == 0 & data$S == 0])
        # 新算法：Horvitz-Thompson 加权均值 sum(Y*w)/sum(w)
        w1 <- data$WeightS[data$TrtA == 1 & data$S == 1]
        w0 <- data$WeightS[data$TrtA == 0 & data$S == 0]
        y1 <- data$Y[data$TrtA == 1 & data$S == 1]
        y0 <- data$Y[data$TrtA == 0 & data$S == 0]
        estY1c  <- sum(y1 * w1) / sum(w1)
        estY0c  <- sum(y0 * w0) / sum(w0)
        estITTc <- estY1c - estY0c
        # 方法一：Hájek sandwich 方差（权重视为已知常数）
        V_Y1c   <- sum(w1^2 * (y1 - estY1c)^2) / sum(w1)^2
        V_Y0c   <- sum(w0^2 * (y0 - estY0c)^2) / sum(w0)^2
        se_Y1c  <- sqrt(V_Y1c)
        se_Y0c  <- sqrt(V_Y0c)
        se_ITTc <- sqrt(V_Y1c + V_Y0c)
        z_stat  <- estITTc / se_ITTc
        tibble(
          type          = 'WeightingS',
          estY1c        = estY1c,
          se_Y1c        = se_Y1c,
          CI_Y1c_lower  = estY1c - z_crit * se_Y1c,
          CI_Y1c_upper  = estY1c + z_crit * se_Y1c,
          estY0c        = estY0c,
          se_Y0c        = se_Y0c,
          CI_Y0c_lower  = estY0c - z_crit * se_Y0c,
          CI_Y0c_upper  = estY0c + z_crit * se_Y0c,
          estITTc       = estITTc,
          se_ITTc       = se_ITTc,
          CI_ITTc_lower = estITTc - z_crit * se_ITTc,
          CI_ITTc_upper = estITTc + z_crit * se_ITTc,
          p_value       = 2 * pnorm(-abs(z_stat))
        )
      },
      'MatchImp' = {
        if (!needs_matching) stop('MatchImp估计尚未计算')
        tibble(
          type = 'MatchImp',
          estY1c = mean(SimData_MatchImp_T1$Y),
          estY0c = mean(SimData_MatchImp_T0$Y),
          estITTc = estY1c - estY0c
        )
      },
      'GLM model' = {
        if (!needs_y_model) stop('GLM model估计尚未计算')
        # 对于GLM model，Y1c = 截距 + TrtA + S + TrtA:S
        # Y0c = 截距（TrtA=0, S=0时所有交互项为0）
        estY1c <- sum(Y_model[c("(Intercept)", "TrtA", "S", "TrtA:S")])
        estY0c <- Y_model["(Intercept)"]
        tibble(type = 'GLM model', estY1c = estY1c, estY0c = estY0c, estITTc = estY1c - estY0c)
      },
      'DRest' = {
        if (!needs_y_model || !needs_s_model) stop('DRest估计需要加权和结果模型')
        phi_1c  <- data$Y1c_DR
        phi_0c  <- data$Y0c_DR
        n       <- nrow(data)
        estY1c  <- mean(phi_1c)
        estY0c  <- mean(phi_0c)
        estITTc <- estY1c - estY0c
        # EIF Sandwich 方差（含 Bessel 自由度校正）：ITTc 用联合影响函数，不能简单相加
        V_Y1c   <- sum((phi_1c - estY1c)^2) / (n * (n - 1))
        V_Y0c   <- sum((phi_0c - estY0c)^2) / (n * (n - 1))
        V_ITTc  <- sum(((phi_1c - estY1c) - (phi_0c - estY0c))^2) / (n * (n - 1))
        se_Y1c  <- sqrt(V_Y1c)
        se_Y0c  <- sqrt(V_Y0c)
        se_ITTc <- sqrt(V_ITTc)
        z_stat  <- estITTc / se_ITTc
        tibble(
          type          = 'DRest',
          estY1c        = estY1c,
          se_Y1c        = se_Y1c,
          CI_Y1c_lower  = estY1c - z_crit * se_Y1c,
          CI_Y1c_upper  = estY1c + z_crit * se_Y1c,
          estY0c        = estY0c,
          se_Y0c        = se_Y0c,
          CI_Y0c_lower  = estY0c - z_crit * se_Y0c,
          CI_Y0c_upper  = estY0c + z_crit * se_Y0c,
          estITTc       = estITTc,
          se_ITTc       = se_ITTc,
          CI_ITTc_lower = estITTc - z_crit * se_ITTc,
          CI_ITTc_upper = estITTc + z_crit * se_ITTc,
          p_value       = 2 * pnorm(-abs(z_stat))
        )
      }
    )
  }

  rows <- lapply(estimators, build_row)
  bind_rows(rows)
}

# ============================================================================
# CalculateBootstrapCI: Bootstrap置信区间计算函数（内存优化版）
# ============================================================================
CalculateBootstrapCI <- function(
  data,
  BootstrapN = 500,
  confidence_level = 0.95,
  true_value = 1.6,
  null_value = 0,
  estimators = c("WeightingS", "MatchImp", "GLM model", "DRest"),
  covariate_names = NULL,
  p_treat = 0.5
){
  SampleSize <- nrow(data)

  # 根据是否提供covariate_names选择估计函数
  estimate_fn <- if (is.null(covariate_names)) {
    function(d) EstimateEffects(d, estimators = estimators, p_treat = p_treat)
  } else {
    function(d) EstimateEffects_flex(d, covariate_names = covariate_names, estimators = estimators,
                                     p_treat = p_treat)
  }

  # 预分配结果列表，避免频繁内存分配
  results_list <- vector("list", length = BootstrapN)
  valid_count <- 0

  # 执行Bootstrap（使用串行计算以避免并行嵌套问题）
  for (b in 1:BootstrapN) {
    tryCatch({
      # 直接使用索引，避免创建新的数据框
      bootstrap_indices <- sample(1:SampleSize, SampleSize, replace=TRUE)
      # 只在需要时创建bootstrap数据
      result <- estimate_fn(data[bootstrap_indices, ])
      if (nrow(result) > 0) {
        valid_count <- valid_count + 1
        results_list[[valid_count]] <- result
      }
    }, error = function(e) {
      # 跳过有问题的Bootstrap样本，不存储空结果
    })
  }
  
  # 只保留有效的结果
  if (valid_count > 0) {
    results_list <- results_list[1:valid_count]
    # 使用do.call(rbind, ...)一次性组合结果，比foreach的rbind更高效
    BootstrapResults <- do.call(rbind, results_list)
    rm(results_list)   # 立即释放bootstrap结果列表
    gc(FALSE)
  } else {
    # 如果没有有效结果，返回空数据框
    return(data.frame(
      type = character(),
      CI_Y1c_lower = numeric(),
      CI_Y1c_upper = numeric(),
      CI_Y0c_lower = numeric(),
      CI_Y0c_upper = numeric(),
      CI_ITTc_lower = numeric(),
      CI_ITTc_upper = numeric(),
      p_value       = numeric(),
      CI_ITTc_cover = logical(),
      CI_ITTc_includes_null = logical(),
      CI_ITTc_significant = logical(),
      stringsAsFactors = FALSE
    ))
  }
  
  # 计算置信区间
  CalculateCI <- function(estimates){
    alpha <- 1 - confidence_level
    lower <- quantile(estimates, alpha/2, na.rm=TRUE)
    upper <- quantile(estimates, 1 - alpha/2, na.rm=TRUE)
    return(c(lower=lower, upper=upper))
  }
  
  # 为每种估计量和每个参数计算置信区间
  CI_Results <- BootstrapResults %>%
    group_by(type) %>%
    summarise(
      CI_Y1c_lower = CalculateCI(estY1c)[1],
      CI_Y1c_upper = CalculateCI(estY1c)[2],
      CI_Y0c_lower = CalculateCI(estY0c)[1],
      CI_Y0c_upper = CalculateCI(estY0c)[2],
      CI_ITTc_lower = CalculateCI(estITTc)[1],
      CI_ITTc_upper = CalculateCI(estITTc)[2],
      p_value = pmin(1, 2 * pmin(
        mean(estITTc <= null_value, na.rm = TRUE),
        mean(estITTc >= null_value, na.rm = TRUE)
      )),
      .groups='drop'
    ) %>%
    # 添加CI是否包含真实值的indicator
    mutate(
      CI_ITTc_cover = (CI_ITTc_lower <= true_value) & (CI_ITTc_upper >= true_value),
      # CI是否包含null_value（即效应是否具有统计显著性：不包含则显著）
      CI_ITTc_includes_null = (CI_ITTc_lower <= null_value) & (CI_ITTc_upper >= null_value),
      CI_ITTc_significant = !CI_ITTc_includes_null
    )

  rm(BootstrapResults)  # 释放合并后的大数据框
  gc(FALSE)

  return(CI_Results)
}

cat("PS_Functions.R 加载完成\n")
cat("可用函数: GenerateData, EstimateEffects, EstimateEffects_flex, CalculateBootstrapCI\n")

