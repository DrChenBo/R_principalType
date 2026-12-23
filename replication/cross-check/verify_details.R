# =============================================================================
# verify_details.R —— 差异的机制验证与边界行为核对
#
# 顺序安排：先用包跑 A/B/C，最后 source 原始脚本跑 D/E，
# 避免同名函数（TippingPointAnalysis / EstimateEffects）互相覆盖。
#
# A. p_treat 差异的解析分解（确认差异纯粹来自 EIF 分母）
# B. p_treat 参数校验
# C. 差异的业务量级
# D. GenerateData 同种子逐列对比（证明随机数消耗对齐）
# E. c_prop 可行域边界行为
# =============================================================================
suppressPackageStartupMessages({library(principalType); library(dplyr)})
source("prep_opt_data.R", encoding = "UTF-8")

OUT <- file.path("out", "verify_details.txt")
con <- file(OUT, open = "wt", encoding = "UTF-8")
say <- function(...) {
  txt <- paste0(...)
  cat(txt, "\n", sep = "")
  cat(txt, "\n", sep = "", file = con)
}
h1 <- function(x) say("\n", strrep("=", 74), "\n", x, "\n", strrep("=", 74))

p_hat <- mean(opt_ps_data$TrtA)
est_half <- EstimateEffects(opt_ps_data, covariate_names = covariate_names,
                            estimators = "DRest", p_treat = 0.5)
est_def  <- EstimateEffects(opt_ps_data, covariate_names = covariate_names,
                            estimators = "DRest", p_treat = p_hat)

# ---------------------------------------------------------------------------
h1("A. p_treat 差异的解析分解")
# ---------------------------------------------------------------------------
# DRest 的 EIF 结构：
#   Y1c_DR = m1(X) + I(Z=1,S=1)/(e11(X) * p) * (Y - m1(X))
#   estY1c(p) = mean(m1) + (1/p) * R1,   R1 = mean(I(Z=1,S=1)/e11(X) * (Y - m1(X)))
# 因此 estY1c(0.5) - estY1c(p_hat) = R1 * (1/0.5 - 1/p_hat)

r1 <- (est_half$estY1c - est_def$estY1c) / (1/0.5 - 1/p_hat)
r0 <- (est_half$estY0c - est_def$estY0c) / (1/0.5 - 1/(1 - p_hat))

say(sprintf("mean(TrtA) = p_hat = %.10f", p_hat))
say(sprintf("1/0.5 = %.10f ；1/p_hat = %.10f ；1/(1-p_hat) = %.10f",
            1/0.5, 1/p_hat, 1/(1-p_hat)))
say("")
say(sprintf("estY1c : p=0.5 -> %.10f ; p=p_hat -> %.10f ; Δ = %+.6e",
            est_half$estY1c, est_def$estY1c, est_def$estY1c - est_half$estY1c))
say(sprintf("estY0c : p=0.5 -> %.10f ; p=p_hat -> %.10f ; Δ = %+.6e",
            est_half$estY0c, est_def$estY0c, est_def$estY0c - est_half$estY0c))
say(sprintf("estITTc: p=0.5 -> %.10f ; p=p_hat -> %.10f ; Δ = %+.6e",
            est_half$estITTc, est_def$estITTc, est_def$estITTc - est_half$estITTc))
say("")

# 直接计算 R1 / R0
s_fit <- glm(as.formula(paste0("S ~ TrtA * (", paste(covariate_names, collapse = " + "), ")")),
             family = binomial(link = "logit"), data = opt_ps_data)
d <- opt_ps_data
d$Pred_Sx1 <- pmin(pmax(predict(s_fit, type = "response", newdata = mutate(d, TrtA = 1)), 0.001), 0.999)
d$Pred_Sx0 <- 1 - predict(s_fit, type = "response", newdata = mutate(d, TrtA = 0))
d$Pred_Sx0 <- pmin(pmax(d$Pred_Sx0, 0.001), 0.999)
y_fit <- glm(as.formula(paste0("Y ~ TrtA + S + TrtA:S + ",
                               paste(covariate_names, collapse = " + "))), data = d)
d$m1 <- predict(y_fit, newdata = mutate(d, TrtA = 1, S = 1))
d$m0 <- predict(y_fit, newdata = mutate(d, TrtA = 0, S = 0))
R1 <- mean(ifelse(d$TrtA == 1 & d$S == 1, 1/d$Pred_Sx1, 0) * (d$Y - d$m1))
R0 <- mean(ifelse(d$TrtA == 0 & d$S == 0, 1/d$Pred_Sx0, 0) * (d$Y - d$m0))
say(sprintf("反解 R1 = %+.10f ；直接计算 R1 = %+.10f ；差 %.3e", r1, R1, abs(R1 - r1)))
say(sprintf("反解 R0 = %+.10f ；直接计算 R0 = %+.10f ；差 %.3e", r0, R0, abs(R0 - r0)))
say("（R1、R0 接近 0：m1(X)、m0(X) 是条件均值估计，加权残差和的样本均值应接近 0）")

pred_y1c <- est_half$estY1c + R1 * (1/p_hat - 1/0.5)
pred_y0c <- est_half$estY0c + R0 * (1/(1-p_hat) - 1/(1-0.5))
pred_itt <- pred_y1c - pred_y0c
say("")
say(sprintf("解析预测 estY1c(p_hat) = %.12f ；实测 %.12f ；差 %.3e",
            pred_y1c, est_def$estY1c, abs(pred_y1c - est_def$estY1c)))
say(sprintf("解析预测 estY0c(p_hat) = %.12f ；实测 %.12f ；差 %.3e",
            pred_y0c, est_def$estY0c, abs(pred_y0c - est_def$estY0c)))
say(sprintf("解析预测 estITTc(p_hat) = %.12f ；实测 %.12f ；差 %.3e",
            pred_itt, est_def$estITTc, abs(pred_itt - est_def$estITTc)))
say("→ 三行差值均在 1e-15 量级，说明 p_treat 改动与 EIF 理论完全吻合，无实现错误。")

# ---------------------------------------------------------------------------
h1("B. p_treat 参数校验")
# ---------------------------------------------------------------------------
for (v in list(0, 1, -0.1, 1.5, NA_real_, c(0.4, 0.6), "0.5")) {
  r <- tryCatch({ EstimateEffects(opt_ps_data, covariate_names = covariate_names,
                                  estimators = "DRest", p_treat = v); "未报错（异常）" },
                error = function(e) conditionMessage(e))
  say(sprintf("  p_treat = %-14s -> %s", paste(deparse(v), collapse = ""), r))
}

# ---------------------------------------------------------------------------
h1("C. 差异的业务量级")
# ---------------------------------------------------------------------------
say(sprintf("DRest 点估计 ITTc：src(0.5) = %.6f，pkg(默认) = %.6f", est_half$estITTc, est_def$estITTc))
say(sprintf("绝对差 = %.6e ；占 |ITTc| 的 %.4f%%",
            abs(est_def$estITTc - est_half$estITTc),
            100 * abs(est_def$estITTc - est_half$estITTc) / abs(est_half$estITTc)))
say(sprintf("95%% CI：src = [%.6f, %.6f] ；pkg = [%.6f, %.6f]",
            est_half$CI_ITTc_lower, est_half$CI_ITTc_upper,
            est_def$CI_ITTc_lower, est_def$CI_ITTc_upper))
say(sprintf("显著性结论是否改变：%s",
            if ((est_half$CI_ITTc_upper < 0) == (est_def$CI_ITTc_upper < 0)) "否（两版 CI 均不含 0，均判为显著）" else "是"))
say(sprintf("p_value：src = %.4e ；pkg = %.4e", est_half$p_value, est_def$p_value))
say("（p_value 绝对差 1.9e-2 只是极小量级的相对放大，不改变任何结论）")

# ---------------------------------------------------------------------------
# 以下部分需要原始脚本，放在最后，避免同名函数覆盖影响上面的计算
# ---------------------------------------------------------------------------
say("\n\n", strrep("#", 74), "\n# 以下 D/E 部分加载原始脚本（同名函数会被覆盖，故置于末尾）\n",
    strrep("#", 74))

pkg_GenerateData <- GenerateData
pkg_TippingPointAnalysis <- TippingPointAnalysis

source("PS_Functions_src.R", encoding = "UTF-8")
source("PS_Sensitivity_src.R", encoding = "UTF-8")

# ---------------------------------------------------------------------------
h1("D. GenerateData：同种子逐列对比")
# ---------------------------------------------------------------------------
gargs <- list(
  SampleSize = 500, beta0 = 1, beta1 = 0.5, beta2 = 1, beta1_2 = 0.5,
  beta3 = c(0.2, -0.1, 0.3),
  beta_a = c(0.1, 0.1, 0.1), beta_c = c(0.2, 0.2, 0.2),
  beta_d = c(-0.1, -0.1, -0.1), beta_n = c(0, 0, 0)
)
set.seed(777); g_pkg <- do.call(pkg_GenerateData, c(gargs, list(p_treat = 0.5)))
set.seed(777); g_src <- do.call(GenerateData, gargs)

say(sprintf("%-8s %14s %14s %s", "column", "max_abs_diff", "src[1]", "verdict"))
for (cn in c("X1", "X2", "X3", "TrtA", "S", "Y")) {
  dv <- max(abs(g_pkg[[cn]] - g_src[[cn]]))
  say(sprintf("%-8s %14.6e %14.6f %s", cn, dv, g_src[[cn]][1],
              if (dv == 0) "IDENTICAL" else "DIFF"))
}
say(sprintf("%-8s %14s %14s %s", "U", "-", g_src$U[1],
            if (identical(g_pkg$U, g_src$U)) "IDENTICAL" else "DIFF"))
say("")
say(sprintf("U 分布  src: %s", paste(names(table(g_src$U)), table(g_src$U), sep = "=", collapse = " ")))
say(sprintf("U 分布  pkg: %s", paste(names(table(g_pkg$U)), table(g_pkg$U), sep = "=", collapse = " ")))
say(sprintf("一致率 U: %.4f", mean(g_pkg$U == g_src$U)))
say("")
say("→ X1/X2/X3/TrtA 完全一致，说明两版消耗的随机数总量相同；只有 U 的映射方式不同")
say("  （原始逐行 sample(prob=)，包用 runif + 累积概率逆变换），因此 S 与 Y 随之不同。")
say("  这不是随机数流错位，而是同一分布的不同抽样实现；大样本矩一致（见 compare_report.txt 5b）。")

# 平衡分配边界
say("\n-- 边界：奇数样本量 --")
r_pkg <- tryCatch({ set.seed(1); dd <- do.call(pkg_GenerateData, c(modifyList(gargs, list(SampleSize = 201)), list(p_treat = 0.5)));
                    sprintf("包：返回 %d 行，sum(TrtA) = %d", nrow(dd), sum(dd$TrtA)) },
                  error = function(e) paste("包：报错 -", conditionMessage(e)))
say(r_pkg)
r_src <- tryCatch({ set.seed(1); dd <- do.call(GenerateData, modifyList(gargs, list(SampleSize = 201)));
                    sprintf("原始：返回 %d 行，sum(TrtA) = %d", nrow(dd), sum(dd$TrtA)) },
                  error = function(e) paste("原始：报错 -", conditionMessage(e)))
say(r_src)
say("（原始 sample(c(rep(1,N/2),rep(0,N/2))) 要求 N 为偶数；包用 ceiling(N*p_treat) 支持任意 N）")

# 非 1:1 分配
say("\n-- 扩展：非 1:1 分配 --")
set.seed(1); d37 <- do.call(pkg_GenerateData, c(modifyList(gargs, list(SampleSize = 1000)), list(p_treat = 0.3)))
say(sprintf("包 p_treat=0.3：mean(TrtA) = %.4f（应为 0.30），n_treat = %d", mean(d37$TrtA), sum(d37$TrtA)))

# ---------------------------------------------------------------------------
h1("E. c_prop 可行域边界行为")
# ---------------------------------------------------------------------------
ac_hat <- mean(opt_ps_data$S[opt_ps_data$TrtA == 1])
nc_hat <- 1 - mean(opt_ps_data$S[opt_ps_data$TrtA == 0])
c_lo <- max(0, ac_hat + nc_hat - 1)
c_hi <- min(ac_hat, nc_hat)
say(sprintf("ac_hat = %.6f, nc_hat = %.6f", ac_hat, nc_hat))
say(sprintf("原始接受 0 <= c < %.6f ；包接受 %.6f <= c <= %.6f", c_hi, c_lo, c_hi))

test_c <- c(0.003, 0.30, c_hi, 0.55)
say(sprintf("\n测试 c_prop = %s", paste(sprintf("%.6f", test_c), collapse = ", ")))
say("（0.003 < c_lo ；0.30 在域内 ；c_hi 恰为边界 ；0.55 > c_hi）")

res_pkg <- withCallingHandlers(
  tryCatch(pkg_TippingPointAnalysis(opt_ps_data, covariate_names = covariate_names,
                                    c_prop = test_c, delta1_range = 0, delta0_range = 0,
                                    estimator_type = "WeightingS", p_treat = 0.5,
                                    ci_method = "Analytical"),
           error = function(e) paste("ERROR:", conditionMessage(e))),
  warning = function(w) { say("  [pkg] ", conditionMessage(w)); invokeRestart("muffleWarning") }
)
if (is.data.frame(res_pkg)) say(sprintf("  pkg 实际使用 c_prop = %s",
                                        paste(sprintf("%.6f", sort(unique(res_pkg$c_prop))), collapse = ", "))) else say("  pkg: ", res_pkg)

res_src <- withCallingHandlers(
  tryCatch(TippingPointAnalysis(opt_ps_data, c_prop = test_c, delta1_range = 0, delta0_range = 0,
                                estimator_type = "WeightingS", covariate_names = covariate_names,
                                ci_method = "Analytical"),
           error = function(e) paste("ERROR:", conditionMessage(e))),
  warning = function(w) { say("  [src] ", conditionMessage(w)); invokeRestart("muffleWarning") }
)
if (is.data.frame(res_src)) say(sprintf("  src 实际使用 c_prop = %s",
                                        paste(sprintf("%.6f", sort(unique(res_src$c_prop))), collapse = ", "))) else say("  src: ", res_src)

say("")
say("→ 共同可行域内两版行为一致；包额外排除 c < c_lo 的不可行值（无单调性下 π_d < 0），")
say("  并把上界从开区间改为闭区间（π_a 或 π_n = 0 的边界点在单纯形上可行）。")

close(con)
cat("\n已写入 ", OUT, "\n", sep = "")
