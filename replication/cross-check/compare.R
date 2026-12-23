# =============================================================================
# compare.R —— 原始程序版本 vs principalType 包的逐元素比对
#
# 输入：out/src_*.rds、out/pkg_*.rds（由 run_src.R / run_pkg.R 生成）
# 输出：out/compare_report.txt（人读）、out/compare_summary.csv（机读）
# =============================================================================
suppressPackageStartupMessages({library(dplyr); library(tidyr)})
dir.create("out", showWarnings = FALSE)

REPORT <- file.path("out", "compare_report.txt")
con <- file(REPORT, open = "wt", encoding = "UTF-8")
say <- function(...) {
  txt <- paste0(...)
  cat(txt, "\n", sep = "")
  cat(txt, "\n", sep = "", file = con)
}
h1 <- function(x) say("\n", strrep("=", 78), "\n", x, "\n", strrep("=", 78))
h2 <- function(x) say("\n--- ", x, " ", strrep("-", max(0, 70 - nchar(x))))

summary_rows <- list()
add_summary <- function(item, n_cols, max_abs, verdict) {
  summary_rows[[length(summary_rows) + 1]] <<- data.frame(
    item = item, n_cols = n_cols, max_abs_diff = max_abs,
    verdict = verdict, stringsAsFactors = FALSE
  )
}

# ---------------------------------------------------------------------------
# 通用比对：按列名对齐，只比数值列
# ---------------------------------------------------------------------------
cmp_df <- function(a, b, label, tol = 1e-10) {
  a <- as.data.frame(a); b <- as.data.frame(b)
  h2(label)
  say(sprintf("行数: src=%d  pkg=%d   列数: src=%d  pkg=%d",
              nrow(a), nrow(b), ncol(a), ncol(b)))

  only_src <- setdiff(names(a), names(b))
  only_pkg <- setdiff(names(b), names(a))
  if (length(only_src)) say("仅 src 有的列: ", paste(only_src, collapse = ", "))
  if (length(only_pkg)) say("仅 pkg 有的列: ", paste(only_pkg, collapse = ", "))

  common <- intersect(names(a), names(b))
  num_common <- common[vapply(a[common], is.numeric, logical(1)) &
                         vapply(b[common], is.numeric, logical(1))]

  if (nrow(a) != nrow(b)) {
    say("!! 行数不一致，无法逐元素比对，只比对汇总统计")
    verdict <- "ROW_MISMATCH"
    add_summary(label, length(num_common), NA_real_, verdict)
    return(invisible(NULL))
  }

  diffs <- vapply(num_common, function(cn) {
    d <- abs(a[[cn]] - b[[cn]])
    if (all(is.na(d))) 0 else max(d, na.rm = TRUE)
  }, numeric(1))

  say(sprintf("%-16s %14s %14s %14s", "column", "max_abs_diff", "src[1]", "pkg[1]"))
  for (cn in num_common) {
    say(sprintf("%-16s %14.6e %14.8f %14.8f", cn, diffs[[cn]], a[[cn]][1], b[[cn]][1]))
  }

  worst <- if (length(diffs)) max(diffs) else 0
  verdict <- if (is.na(worst)) "NA" else if (worst == 0) "IDENTICAL" else if (worst < tol) "MATCH" else "DIFF"
  say(sprintf(">> 最大绝对差 = %.6e  →  %s", worst, verdict))
  add_summary(label, length(num_common), worst, verdict)
  invisible(diffs)
}

# ---------------------------------------------------------------------------
# 1. 观测边际
# ---------------------------------------------------------------------------
h1("1. 观测边际与可行域")
ms <- readRDS("out/src_margins.rds")
mp <- readRDS("out/pkg_margins.rds")
say(sprintf("样本量 n            : src=%d   pkg=%d", ms$n, mp$n))
say(sprintf("处理组人数          : src=%d   pkg=%d", ms$n_treat, mp$n_treat))
say(sprintf("mean(TrtA)          : src=%.10f pkg=%.10f  diff=%.3e",
            ms$p_treat, mp$p_treat, abs(ms$p_treat - mp$p_treat)))
say(sprintf("ac_hat              : src=%.10f pkg=%.10f  diff=%.3e",
            ms$ac_hat, mp$ac_hat, abs(ms$ac_hat - mp$ac_hat)))
say(sprintf("nc_hat              : src=%.10f pkg=%.10f  diff=%.3e",
            ms$nc_hat, mp$nc_hat, abs(ms$nc_hat - mp$nc_hat)))
say(sprintf("c_prop 下界         : src=%.10f pkg=%.10f  <- 设计差异",
            ms$c_lo, mp$c_lo))
say(sprintf("c_prop 上界         : src=%.10f (开) pkg=%.10f (闭)  <- 设计差异",
            ms$c_hi, mp$c_hi))
say(sprintf("src 可行域          : %s", ms$range_lab))
say(sprintf("pkg 可行域          : %s", mp$range_lab))
say(sprintf("p_treat 默认值      : src=0.5 (硬编码)  pkg=%.10f (= mean(TrtA))  diff=%.3e",
            mp$p_treat, abs(0.5 - mp$p_treat)))
add_summary("1. margins: n / n_treat / ac_hat / nc_hat",
            4, max(abs(c(ms$n - mp$n, ms$n_treat - mp$n_treat,
                         ms$ac_hat - mp$ac_hat, ms$nc_hat - mp$nc_hat))),
            if (isTRUE(all.equal(c(ms$n, ms$n_treat, ms$ac_hat, ms$nc_hat),
                                 c(mp$n, mp$n_treat, mp$ac_hat, mp$nc_hat)))) "IDENTICAL" else "DIFF")

# ---------------------------------------------------------------------------
# 2. 点估计
# ---------------------------------------------------------------------------
h1("2. 点估计 EstimateEffects")
es <- readRDS("out/src_est.rds")
ep <- readRDS("out/pkg_est.rds")

cmp_df(es$WeightingS, ep$WeightingS, "2a. WeightingS：src vs pkg（预期完全一致）")
cmp_df(es$DRest, ep$DRest_half, "2b. DRest：src vs pkg[p_treat=0.5]（预期完全一致）")
cmp_df(es$DRest, ep$DRest_default, "2c. DRest：src vs pkg[默认 p_treat=mean(TrtA)]（预期有差异）")
cmp_df(ep$DRest_default, ep$DRest_ptreat, "2d. pkg 默认 vs pkg[p_treat=mean(TrtA)]（预期完全一致）")

# ---------------------------------------------------------------------------
# 3. 敏感分析网格
# ---------------------------------------------------------------------------
h1("3. TippingPointAnalysis 网格")
ss <- readRDS("out/src_sens.rds")
sp_half <- readRDS("out/pkg_sens_half.rds")
sp_def  <- readRDS("out/pkg_sens_def.rds")

say(sprintf("c_prop 网格: %s", paste(sprintf("%.6f", ss$c_prop), collapse = ", ")))
say(sprintf("delta1 网格: %s", paste(sprintf("%.4f", ss$delta1), collapse = ", ")))
say(sprintf("delta0 网格: %s", paste(sprintf("%.4f", ss$delta0), collapse = ", ")))
say(sprintf("src 网格行数=%d   pkg(p_treat=0.5) 行数=%d   pkg(默认) 行数=%d",
            nrow(ss$sens), nrow(sp_half$sens), nrow(sp_def$sens)))

key <- c("type", "c_prop", "delta1", "delta0")
ord <- function(d) d[do.call(order, d[key]), , drop = FALSE]

h2("3a. 全网格：src vs pkg[p_treat=0.5]（预期完全一致）")
cmp_df(ord(ss$sens), ord(sp_half$sens), "3a. 网格 src vs pkg[p_treat=0.5]")

h2("3b. 全网格：src vs pkg[默认]（WeightingS 行应一致，DRest 行应有差异）")
s1 <- ord(ss$sens); s2 <- ord(sp_def$sens)
cmp_df(s1[s1$type == "WeightingS", ], s2[s2$type == "WeightingS", ],
       "3b-1. 网格 WeightingS 行：src vs pkg[默认]（预期完全一致）")
cmp_df(s1[s1$type == "DRest", ], s2[s2$type == "DRest", ],
       "3b-2. 网格 DRest 行：src vs pkg[默认]（预期有差异）")

# DRest 差异随 delta 的变化
d1 <- s1[s1$type == "DRest", ]; d2 <- s2[s2$type == "DRest", ]
if (nrow(d1) == nrow(d2)) {
  h2("3c. DRest 差异分解：按 c_prop 汇总")
  dd <- data.frame(
    c_prop = d1$c_prop,
    diff_ITTc = d2$estITTc - d1$estITTc,
    diff_Y1c = d2$estY1c - d1$estY1c,
    diff_Y0c = d2$estY0c - d1$estY0c
  )
  agg <- dd %>% group_by(c_prop) %>%
    summarise(max_abs_ITTc = max(abs(diff_ITTc)),
              max_abs_Y1c = max(abs(diff_Y1c)),
              max_abs_Y0c = max(abs(diff_Y0c)), .groups = "drop")
  print(agg)
  for (i in seq_len(nrow(agg))) {
    say(sprintf("c_prop=%.4f  max|ΔITTc|=%.6e  max|ΔY1c|=%.6e  max|ΔY0c|=%.6e",
                agg$c_prop[i], agg$max_abs_ITTc[i], agg$max_abs_Y1c[i], agg$max_abs_Y0c[i]))
  }
  # 检验差异是否与 delta 无关（纯 p_treat 效应，应与 delta 平移无关）
  say(sprintf("ΔITTc 的极差（跨 delta）: %.3e  （若接近 0，说明差异只来自 p_treat，不随 delta 变化）",
              max(dd$diff_ITTc) - min(dd$diff_ITTc)))
}

# ---------------------------------------------------------------------------
# 4. Bootstrap
# ---------------------------------------------------------------------------
h1("4. CalculateBootstrapCI（同种子）")
bs <- readRDS("out/src_boot.rds")
bp <- readRDS("out/pkg_boot_half.rds")
cmp_df(bs, bp, "4. bootstrap src vs pkg[p_treat=0.5]")

# ---------------------------------------------------------------------------
# 5. GenerateData
# ---------------------------------------------------------------------------
h1("5. GenerateData")
gs <- readRDS("out/src_gen.rds")
gp <- readRDS("out/pkg_gen.rds")
cmp_df(gs, gp, "5a. 同种子小样本（预期不同：随机数消耗序列已改）")

say("\n前 6 行对照：")
say(sprintf("%-3s %-10s %-10s | %-10s %-10s | %-4s %-4s | %-10s %-10s",
            "i", "src.X1", "pkg.X1", "src.S", "pkg.S", "srcU", "pkgU", "src.Y", "pkg.Y"))
for (i in 1:6) {
  say(sprintf("%-3d %-10.5f %-10.5f | %-10.0f %-10.0f | %-4s %-4s | %-10.5f %-10.5f",
              i, gs$X1[i], gp$X1[i], gs$S[i], gp$S[i], gs$U[i], gp$U[i], gs$Y[i], gp$Y[i]))
}
say(sprintf("\nU 分布  src: %s", paste(names(table(gs$U)), table(gs$U), sep = "=", collapse = " ")))
say(sprintf("U 分布  pkg: %s", paste(names(table(gp$U)), table(gp$U), sep = "=", collapse = " ")))
say(sprintf("S 均值  src=%.4f  pkg=%.4f", mean(gs$S), mean(gp$S)))
say(sprintf("Y 均值  src=%.4f  pkg=%.4f", mean(gs$Y), mean(gp$Y)))
say(sprintf("TrtA 均值 src=%.4f  pkg=%.4f", mean(gs$TrtA), mean(gp$TrtA)))

h2("5b. 大样本分布（n=20000，同种子）")
gbs <- readRDS("out/src_genbig.rds")
gbp <- readRDS("out/pkg_genbig.rds")
dist_tab <- data.frame(
  quantity = c("mean(TrtA)", "mean(S)", "mean(Y)",
               "P(U=a)", "P(U=c)", "P(U=d)", "P(U=n)",
               "mean(Y|TrtA=1,S=1)", "mean(Y|TrtA=0,S=0)",
               "sd(Y)"),
  src = c(mean(gbs$TrtA), mean(gbs$S), mean(gbs$Y),
          mean(gbs$U == "a"), mean(gbs$U == "c"), mean(gbs$U == "d"), mean(gbs$U == "n"),
          mean(gbs$Y[gbs$TrtA == 1 & gbs$S == 1]), mean(gbs$Y[gbs$TrtA == 0 & gbs$S == 0]),
          sd(gbs$Y)),
  pkg = c(mean(gbp$TrtA), mean(gbp$S), mean(gbp$Y),
          mean(gbp$U == "a"), mean(gbp$U == "c"), mean(gbp$U == "d"), mean(gbp$U == "n"),
          mean(gbp$Y[gbp$TrtA == 1 & gbp$S == 1]), mean(gbp$Y[gbp$TrtA == 0 & gbp$S == 0]),
          sd(gbp$Y)),
  stringsAsFactors = FALSE
)
dist_tab$diff <- dist_tab$pkg - dist_tab$src
say(sprintf("%-22s %12s %12s %12s", "quantity", "src", "pkg", "diff"))
for (i in seq_len(nrow(dist_tab))) {
  say(sprintf("%-22s %12.6f %12.6f %12.6f",
              dist_tab$quantity[i], dist_tab$src[i], dist_tab$pkg[i], dist_tab$diff[i]))
}
say(sprintf("\n大样本最大绝对差 = %.6e（应远小于抽样误差，约 1/sqrt(20000) = %.4f）",
            max(abs(dist_tab$diff)), 1 / sqrt(20000)))
add_summary("5b. 大样本分布矩（n=20000）", nrow(dist_tab),
            max(abs(dist_tab$diff)),
            if (max(abs(dist_tab$diff)) < 0.02) "MATCH" else "DIFF")

# ---------------------------------------------------------------------------
# 汇总
# ---------------------------------------------------------------------------
h1("汇总")
sm <- do.call(rbind, summary_rows)
print(sm)
say(sprintf("\n%-56s %10s  %s", "item", "max_abs", "verdict"))
for (i in seq_len(nrow(sm))) {
  say(sprintf("%-56s %10.3e  %s", substr(sm$item[i], 1, 56), sm$max_abs_diff[i], sm$verdict[i]))
}
write.csv(sm, file.path("out", "compare_summary.csv"), row.names = FALSE)
write.csv(dist_tab, file.path("out", "compare_gendist.csv"), row.names = FALSE)
close(con)
cat("\n报告已写入 ", REPORT, "\n", sep = "")
