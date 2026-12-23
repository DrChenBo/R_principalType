suppressPackageStartupMessages({library(medicaldata); library(dplyr)})
data(opt)
opt2 <- filter(opt, EDC.necessary. != "   ") %>%
  mutate(Completed.EDC = trimws(if_else(EDC.necessary. == "No ", "No", Completed.EDC)))

cat("opt2 行数:", nrow(opt2), "\n\n")
vars <- c("Use.Alc","Drug.Add","Black","Nat.Am","Asian","Hisp","Any.live.ptb.sb.sp.ab.in.ab","Gest.diab")
cat("=== 原始取值（含空/空格，useNA=always）===\n")
for (v in vars) {
  x <- opt2[[v]]
  cat("\n--", v, "class:", class(x), "\n")
  tb <- table(x, useNA = "always")
  print(tb)
  # 检查 trim 后是否为空
  xs <- trimws(as.character(x))
  cat("trim 后为空字符串:", sum(xs == "", na.rm = TRUE), " 其他非Yes/No值:",
      paste(unique(xs[!is.na(xs) & xs != "Yes" & xs != "No" & xs != ""]), collapse=" | "), "\n")
}

cat("\n=== 各变量 Yes/No/其他 计数 ===\n")
for (v in vars) {
  xs <- trimws(as.character(opt2[[v]]))
  cat(sprintf("%-28s Yes=%d No=%d 空=%d 其他=%d NA=%d\n", v,
      sum(xs=="Yes",na.rm=TRUE), sum(xs=="No",na.rm=TRUE), sum(xs=="",na.rm=TRUE),
      sum(!is.na(xs) & xs!="" & xs!="Yes" & xs!="No"), sum(is.na(xs))))
}

cat("\n=== 连续变量缺失 ===\n")
for (v in c("Age","BMI","BL.PD.avg","V5.PD.avg")) {
  x <- suppressWarnings(as.numeric(as.character(opt2[[v]])))
  cat(sprintf("%-12s 非数值/NA=%d  空字符串=%d\n", v, sum(is.na(x)),
      sum(trimws(as.character(opt2[[v]]))=="", na.rm=TRUE)))
}
