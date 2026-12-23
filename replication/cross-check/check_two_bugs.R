# 回归检查：验证 confidence_level 与 Bootstrap 分支两个 bug 的修复状态。
# 只读，不修改任何包代码或分析脚本。
suppressPackageStartupMessages({
  library(principalType)
  library(dplyr)
})

setwd("/Coze/Drive/Principal_type/analysis/cross-check")
source("prep_opt_data.R", encoding = "UTF-8")

cov <- covariate_names
line <- function(x) cat("\n", strrep("=", 72), "\n", x, "\n", strrep("=", 72), "\n", sep = "")

# =============================================================================
line("BUG 1：confidence_level 是否在 Analytical CI 下生效")
# =============================================================================

run_an <- function(cl) {
  TippingPointAnalysis(
    data = opt_ps_data, covariate_names = cov,
    c_prop = 0.30,
    delta1_range = 0, delta0_range = 0,
    estimator_type = c("WeightingS", "DRest"),
    p_treat = 0.5,
    ci_method = "Analytical",
    confidence_level = cl,
    parallel = FALSE, verbose = FALSE
  )
}

s95 <- run_an(0.95)
s90 <- run_an(0.90)
target <- qnorm(0.95) / qnorm(0.975)

cat(sprintf("期望 90%%/95%% 半宽比 = qnorm(0.95)/qnorm(0.975) = %.10f\n", target))
cat("（比值 = 1 说明 confidence_level 被忽略；= 0.8392 说明生效）\n\n")

ok1 <- TRUE
for (i in seq_len(nrow(s95))) {
  hw95 <- (s95$CI_ITTc_upper[i] - s95$CI_ITTc_lower[i]) / 2
  hw90 <- (s90$CI_ITTc_upper[i] - s90$CI_ITTc_lower[i]) / 2
  ratio <- hw90 / hw95
  pass <- abs(ratio - target) < 1e-9
  ok1 <- ok1 && pass
  cat(sprintf("%-12s 95%%半宽 = %.10f   90%%半宽 = %.10f   比值 = %.10f  %s\n",
              s95$type[i], hw95, hw90, ratio, if (pass) "PASS" else "FAIL"))
}

cat("\n--- 临界值直接检验（WeightingS）---\n")
r <- s90[1, ]
cat(sprintf("se_ITTc      = %.10f\n", r$se_ITTc))
cat(sprintf("90%% 实测半宽 = %.10f\n", (r$CI_ITTc_upper - r$CI_ITTc_lower) / 2))
cat(sprintf("qnorm(0.95)*se = %.10f   <- 应精确吻合\n", qnorm(0.95) * r$se_ITTc))
cat(sprintf("1.96*se        = %.10f   <- 旧硬编码值，应不吻合\n", 1.96 * r$se_ITTc))

cat("\n--- 属性与计算是否一致 ---\n")
cat(sprintf("attr(s95) = %s ；attr(s90) = %s\n",
            attr(s95, "confidence_level"), attr(s90, "confidence_level")))
attr_ok <- isTRUE(all.equal(attr(s90, "confidence_level"), 0.90))
cat(sprintf("属性记录 %s\n", if (attr_ok) "与实际计算一致 PASS" else "FAIL"))

cat("\n--- confidence_level 参数校验 ---\n")
for (bad in list(0, 1, -0.1, 1.5, NA_real_, c(0.9, 0.95), "0.95")) {
  res <- tryCatch({
    EstimateEffects(opt_ps_data, covariate_names = cov,
                    estimators = "WeightingS", confidence_level = bad)
    "未报错"
  }, error = function(e) conditionMessage(e))
  cat(sprintf("  confidence_level = %-14s -> %s\n",
              paste(format(bad), collapse = ","), res))
}

# =============================================================================
line("BUG 2：ci_method = 'Bootstrap' 分支是否可用")
# =============================================================================

set.seed(1)
boot <- CalculateBootstrapCI(
  data = opt_ps_data, covariate_names = cov,
  BootstrapN = 20, confidence_level = 0.95,
  true_value = NULL, null_value = 0,
  estimators = c("WeightingS", "DRest"),
  p_treat = 0.5
)
cat("CalculateBootstrapCI 返回列：\n  ", paste(names(boot), collapse = ", "), "\n")
ok2a <- "p_value" %in% names(boot)
cat(sprintf("含 p_value 列？ %s\n", if (ok2a) "是 PASS" else "否 FAIL"))
cat("\np_value 取值：\n")
print(boot[, c("type", "CI_ITTc_lower", "CI_ITTc_upper", "p_value")])

cat("\nTippingPointAnalysis 的 Bootstrap 分支：\n")
res <- tryCatch(
  TippingPointAnalysis(
    data = opt_ps_data, covariate_names = cov,
    c_prop = 0.30,
    delta1_range = 0, delta0_range = 0,
    estimator_type = "WeightingS",
    p_treat = 0.5,
    ci_method = "Bootstrap",
    BootstrapN = 20,
    confidence_level = 0.95,
    parallel = FALSE, verbose = FALSE
  ),
  error = function(e) e
)

if (inherits(res, "error")) {
  ok2b <- FALSE
  cat("  FAIL 报错：", conditionMessage(res), "\n")
} else {
  ok2b <- TRUE
  cat("  PASS 未报错，返回", nrow(res), "行\n")
  print(res[, c("type", "c_prop", "delta1", "delta0", "CI_ITTc_lower", "CI_ITTc_upper", "p_value")])
}

# =============================================================================
line("汇总")
# =============================================================================
cat(sprintf("BUG 1（confidence_level 生效）：%s\n", if (ok1 && attr_ok) "已修复" else "仍有问题"))
cat(sprintf("BUG 2（Bootstrap 分支可用）：%s\n", if (ok2a && ok2b) "已修复" else "仍有问题"))
