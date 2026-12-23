#Setup environment 
.vsc.attach() # 加载Visual Studio Code的调试功能
#install.packages("tidyverse")
#install.packages("reshape2")
#install.packages("lubridate")
#install.packages("foreach")
#install.packages("doSNOW")
#install.packages("broom")
#install.packages("MatchIt")
#install.packages("optmatch")
#install.packages("parallel")
#install.packages("doRNG")
#install.packages("ggplot2")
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
FolderLocation <- paste0(getwd(),"/output/")
cores <- detectCores(logical = F)


Simu <- tribble(~sim,~type,~estY1c,~estY0c,~estITTc,~Y1c,~Y0c)

# 模拟输入的估计器类型，可按需修改
estimator_choices <- c("WeightingS", "MatchImp", "GLM model", "DRest")

# 数据生成函数
GenerateData <- function(SampleSize, beta0, beta1, beta2, beta1_2, beta3, beta_a, beta_c, beta_d, beta_n){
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

  #Z <- rbinom(SampleSize, size = 1, prob = 0.5)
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
   #模拟样本量验证
  #Y <- beta0 + beta1*Z + beta2*1 + beta1_2*Z*1 + X %*% beta3 + epsilon
  #mean(Y[Z==1])-mean(Y[Z==0])
  #sd(Y[Z==1]); sd(Y[Z==0])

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

# Bootstrap CI计算函数
CalculateBootstrapCI <- function(
  data,
  BootstrapN = 500,
  confidence_level = 0.95,
  true_value = 1.6,
  null_value = 0,
  estimators = c("WeightingS", "MatchImp", "GLM model", "DRest")
){
  SampleSize <- nrow(data)
  
  # 执行Bootstrap（使用串行计算以避免并行嵌套问题）
  BootstrapResults <- foreach (b = 1:BootstrapN, .combine = rbind, 
                             .packages =c("tidyverse","MatchIt","optmatch")) %do% {
    bootstrap_indices <- sample(1:SampleSize, SampleSize, replace=TRUE)
    bootstrap_data <- data[bootstrap_indices, ]
    EstimateEffects(bootstrap_data, estimators = estimators)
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
      .groups='drop'
    ) %>%
    # 添加CI是否包含真实值的indicator
    mutate(
      CI_ITTc_cover = (CI_ITTc_lower <= true_value) & (CI_ITTc_upper >= true_value),
      # CI是否包含null_value（即效应是否具有统计显著性：不包含则显著）
      CI_ITTc_includes_null = (CI_ITTc_lower <= null_value) & (CI_ITTc_upper >= null_value),
      CI_ITTc_significant = !CI_ITTc_includes_null
    )
  
  return(CI_Results)
}

# 效应估计函数
EstimateEffects <- function(data, estimators = "WeightingS"){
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
    SxGfit_model <- glm(S ~ TrtA * (X1 + X2 + X3), family = binomial(link = 'logit'), data = data)
    predic_S1c <- mutate(data, TrtA = 1)
    predic_S0c <- mutate(data, TrtA = 0)
    PoS1 <- mean(data$S[data$TrtA == 1])
    PoS0 <- 1 - mean(data$S[data$TrtA == 0])
    data <- mutate(
      data,
      Pred_Sx1 = predict(SxGfit_model, type = 'response', newdata = predic_S1c),
      Pred_Sx0 = 1 - predict(SxGfit_model, type = 'response', newdata = predic_S0c),
      WeightS = case_when(
        TrtA == 1 & S == 1 ~ PoS1 / Pred_Sx1,
        TrtA == 0 & S == 0 ~ PoS0 / Pred_Sx0
      )
    )
  }

  if (needs_matching) {
    SimData_MatchImp_T1 <- tryCatch({
      matchT1 <- matchit(S ~ X1 + X2 + X3, data = data[data$TrtA == 1, ], distance = 'glm', method = 'full', estimand = 'ATC')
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
      matchT0 <- matchit(S ~ X1 + X2 + X3, data = data[data$TrtA == 0, ], distance = 'glm', method = 'full', estimand = 'ATT')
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
        Y1c_DR = Y1c_pred + (TrtA == 1 & S == 1) / (Pred_Sx1 * 0.5) * (Y - Y1c_pred),
        Y0c_DR = Y0c_pred + (TrtA == 0 & S == 0) / (Pred_Sx0 * 0.5) * (Y - Y0c_pred)
      )
    }
  }

  build_row <- function(estimator) {
    switch(
      estimator,
      'WeightingS' = {
        if (!needs_s_model) stop('WeightingS估计尚未计算')
        estY1c <- mean((data$Y * data$WeightS)[data$TrtA == 1 & data$S == 1])
        estY0c <- mean((data$Y * data$WeightS)[data$TrtA == 0 & data$S == 0])
        tibble(type = 'WeightingS', estY1c = estY1c, estY0c = estY0c, estITTc = estY1c - estY0c)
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
        estY1c <- mean(data$Y1c_DR)
        estY0c <- mean(data$Y0c_DR)
        tibble(type = 'DRest', estY1c = estY1c, estY0c = estY0c, estITTc = estY1c - estY0c)
      }
    )
  }

  rows <- lapply(estimators, build_row)
  bind_rows(rows)
}

starttime=proc.time()
cl <- makeCluster(cores-2)
registerDoSNOW(cl)

SimN=10;SampleSize=20
# Bootstrap CI计算选项（设置为TRUE时为每次模拟计算bootstrap CI）
calculate_bootstrap_ci <- TRUE  # 设置为TRUE启用bootstrap CI计算
bootstrap_n <- 500  # 每次模拟的bootstrap次数（减少次数以提高速度）
true_value <- 1.6  # 真实的ITT效应值（用于计算CI覆盖率）
# 注意：启用bootstrap CI会显著增加计算时间
# 建议在测试时设置calculate_bootstrap_ci = FALSE和较小的bootstrap_n
# 在正式分析时设置calculate_bootstrap_ci = TRUE和较大的bootstrap_n（如500）

# 设置进度条
Pbar <- txtProgressBar(min=1, max=SimN, style=3)
progress <- function(n) setTxtProgressBar(Pbar, n)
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

#Sim1trail <- SimCore(n=1,SampleSize=300,beta0=beta0,beta1=beta1,beta2=beta2,beta1_2=beta1_2,beta3=beta3,beta_a=beta_a,beta_c=beta_c,beta_d=beta_d,beta_n=beta_n)

registerDoRNG(seed = 999) 
Simu <- foreach (n = 1: SimN, .combine = rbind, .packages =c("tidyverse","MatchIt","optmatch" ), .options.snow = opts)  %dopar% {
  data <- GenerateData(SampleSize=SampleSize, beta0=beta0, beta1=beta1, 
                     beta2=beta2, beta1_2=beta1_2, beta3=beta3,
                     beta_a=beta_a, beta_c=beta_c, 
                     beta_d=beta_d, beta_n=beta_n)
  
  if (calculate_bootstrap_ci) {
    # 计算bootstrap CI（传递真实值参数）
    ci_results <- CalculateBootstrapCI(
      data,
      BootstrapN = bootstrap_n,
      true_value = true_value,
      estimators = estimator_choices
    )
    
    # 获取点估计
    point_estimates <- EstimateEffects(data, estimators = estimator_choices)
    
    # 合并结果
    point_estimates %>%
      left_join(ci_results, by="type") %>%
      mutate(sim=n)
  } else {
    # 只计算点估计
    EstimateEffects(data, estimators = estimator_choices) %>%
      mutate(sim=n)
  }
}
# 关闭进度条和集群
close(Pbar)
stopCluster(cl)

Simu <- mutate(Simu,  BisPopITTc=estITTc-1.6,MSEPopITTc=BisPopITTc**2)
endtime=proc.time()
time=endtime-starttime
print(paste0('执行时间：',time[3][[1]]/60,'分'))

#summary(filter(Simu,type=="WeightingG"))
summary(filter(Simu,type=="WeightingS"))
summary(filter(Simu,type=="MatchImp"))
summary(filter(Simu,type=="GLM model"))
summary(filter(Simu,type=="DRest"))

# 如果启用了bootstrap CI，显示和保存CI结果
if (calculate_bootstrap_ci) {
  print("Bootstrap CI结果摘要：")
  CI_Summary <- Simu %>%
    group_by(type) %>%
    summarise(
      mean_CI_Y1c_lower = mean(CI_Y1c_lower, na.rm=TRUE),
      mean_CI_Y1c_upper = mean(CI_Y1c_upper, na.rm=TRUE),
      mean_CI_Y0c_lower = mean(CI_Y0c_lower, na.rm=TRUE),
      mean_CI_Y0c_upper = mean(CI_Y0c_upper, na.rm=TRUE),
      mean_CI_ITTc_lower = mean(CI_ITTc_lower, na.rm=TRUE),
      mean_CI_ITTc_upper = mean(CI_ITTc_upper, na.rm=TRUE),
      # CI覆盖率
      coverage_ITTc = mean(CI_ITTc_cover, na.rm=TRUE),
      .groups='drop'
    )
  print(CI_Summary)
  
  # 保存包含CI的完整结果
  write.csv(Simu, paste0(FolderLocation, "Simulation_with_BootstrapCI_n", SampleSize, ".csv"), row.names=FALSE)
  write.csv(CI_Summary, paste0(FolderLocation, "CI_Coverage_Summary_n", SampleSize, ".csv"), row.names=FALSE)
  print(paste0("完整结果已保存到：", FolderLocation, "Simulation_with_BootstrapCI_n", SampleSize, ".csv"))
  print(paste0("CI覆盖率汇总已保存到：", FolderLocation, "CI_Coverage_Summary_n", SampleSize, ".csv"))
}


ggplot(Simu,aes(x = estITTc,linetype=type,color=type)) +
  geom_density(linewidth=0.5) +
  geom_vline(aes(xintercept=1.6),col="#7a7272") +
  labs(linetype="Type",color="Type",x="Principal type effect estimate",y="Density") +
  xlim(-0.5,4)

ggsave(paste0(FolderLocation, "ITT_Estimate_Density_n", SampleSize, ".pdf"),
       width = 8, height = 5)
print(paste0("密度图已保存到：", FolderLocation, "ITT_Estimate_Density_n", SampleSize, ".pdf"))


# ============================================================================
# EstimateEffects_flex: 支持任意数量协变量的灵活版本
# ============================================================================
# 功能：与EstimateEffects相同，但支持动态指定协变量
# 参数：
#   data: 数据框，必须包含TrtA, S, Y和指定的协变量
#   covariate_names: 字符向量，协变量名称
#   estimators: 估计方法，可选"WeightingS", "MatchImp", "GLM model", "DRest"
# 返回：tibble，包含type, estY1c, estY0c, estITTc列
# ============================================================================

EstimateEffects_flex <- function(data, covariate_names, estimators = c("WeightingS", "MatchImp", "GLM model", "DRest"), verbose = FALSE) {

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

    SxGfit_model <- glm(s_formula, family = binomial(link = 'logit'), data = data)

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

    data <- mutate(
      data,
      Pred_Sx1 = predict(SxGfit_model, type = 'response', newdata = predic_S1c),
      Pred_Sx0 = 1 - predict(SxGfit_model, type = 'response', newdata = predic_S0c),
      WeightS = case_when(
        TrtA == 1 & S == 1 ~ PoS1 / Pred_Sx1,
        TrtA == 0 & S == 0 ~ PoS0 / Pred_Sx0
      )
    )
    if (verbose) cat("[诊断] S模型拟合完成\n")
  }

  # 匹配插补
  if (needs_matching) {
    match_formula <- as.formula(paste0("S ~ ", cov_formula_str))

    SimData_MatchImp_T1 <- tryCatch({
      matchT1 <- matchit(match_formula, data = data[data$TrtA == 1, ],
                        distance = 'glm', method = 'full', estimand = 'ATC')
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
                        distance = 'glm', method = 'full', estimand = 'ATT')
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
        Y1c_DR = Y1c_pred + (TrtA == 1 & S == 1) / (Pred_Sx1 * 0.5) * (Y - Y1c_pred),
        Y0c_DR = Y0c_pred + (TrtA == 0 & S == 0) / (Pred_Sx0 * 0.5) * (Y - Y0c_pred)
      )
    }
  }

  # 构建结果
  build_row <- function(estimator) {
    switch(
      estimator,
      'WeightingS' = {
        if (!needs_s_model) stop('WeightingS估计尚未计算')
        estY1c <- mean((data$Y * data$WeightS)[data$TrtA == 1 & data$S == 1])
        estY0c <- mean((data$Y * data$WeightS)[data$TrtA == 0 & data$S == 0])
        tibble(type = 'WeightingS', estY1c = estY1c, estY0c = estY0c, estITTc = estY1c - estY0c)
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
        estY1c <- mean(data$Y1c_DR)
        estY0c <- mean(data$Y0c_DR)
        tibble(type = 'DRest', estY1c = estY1c, estY0c = estY0c, estITTc = estY1c - estY0c)
      }
    )
  }

  rows <- lapply(estimators, build_row)
  bind_rows(rows)
}

