suppressPackageStartupMessages({library(medicaldata); library(dplyr)})
data(opt)
opt2 <- filter(opt, EDC.necessary. != "   ") %>%
  mutate(Completed.EDC = trimws(if_else(EDC.necessary. == "No ", "No", Completed.EDC)),
         Birth.outcome = trimws(Birth.outcome)) %>%
  filter(Birth.outcome == "Live birth")

cat("live birth 子集:", nrow(opt2), "\n\n")
vars <- c("Use.Alc","Drug.Add","Black","Nat.Am","Asian","Hisp","Any.live.ptb.sb.sp.ab.in.ab","Gest.diab")
cat("=== live birth 子集中各协变量缺失（空字符串 + 真NA）===\n")
for (v in vars) {
  xs <- trimws(as.character(opt2[[v]]))
  empty <- sum(xs == "", na.rm = TRUE)
  realna <- sum(is.na(xs))
  cat(sprintf("%-28s 空=%3d  真NA=%3d  合计缺失=%3d (%.1f%%)\n", v, empty, realna,
      empty+realna, 100*(empty+realna)/nrow(opt2)))
}
cat(sprintf("%-28s %s\n", "BMI", paste0("缺失=", sum(is.na(suppressWarnings(as.numeric(as.character(opt2$BMI))))))))
cat(sprintf("%-28s %s\n", "V5.PD.avg", paste0("缺失=", sum(is.na(suppressWarnings(as.numeric(as.character(opt2$V5.PD.avg))))))))

cat("\n=== Hisp 缺失是否与治疗组相关 ===\n")
opt2 <- opt2 %>% mutate(TrtA = as.numeric(Group=="T"),
  Hisp_miss = is.na(trimws(as.character(Hisp))) | trimws(as.character(Hisp))=="")
print(table(TrtA = opt2$TrtA, Hisp_miss = opt2$Hisp_miss))

cat("\n=== 各变量缺失对样本量的边际影响（live birth 子集）===\n")
d <- opt2 %>% transmute(
  TrtA = as.numeric(Group=="T"), S = as.numeric(Completed.EDC=="Yes"),
  Y = suppressWarnings(as.numeric(as.character(V5.PD.avg))),
  Use.Alc = trimws(as.character(Use.Alc)), Drug.Add = trimws(as.character(Drug.Add)),
  Black = trimws(as.character(Black)), Nat.Am = trimws(as.character(Nat.Am)),
  Asian = trimws(as.character(Asian)), Hisp = trimws(as.character(Hisp)),
  Any.live = trimws(as.character(Any.live.ptb.sb.sp.ab.in.ab)),
  Gest.diab = trimws(as.character(Gest.diab)),
  Age = suppressWarnings(as.numeric(as.character(Age))),
  BMI = suppressWarnings(as.numeric(as.character(BMI))),
  BL.PD.avg = suppressWarnings(as.numeric(as.character(BL.PD.avg))))
n0 <- nrow(d)
cat("起始:", n0, "\n")
cat("Y 非缺失:", sum(!is.na(d$Y)), "\n")
cat("Y + Hisp 非缺失:", sum(!is.na(d$Y) & d$Hisp %in% c("Yes","No")), "\n")
cat("Y + Hisp + Any.live 非缺失:", sum(!is.na(d$Y) & d$Hisp %in% c("Yes","No") & d$Any.live %in% c("Yes","No")), "\n")
cat("再 + BMI:", sum(!is.na(d$Y) & d$Hisp %in% c("Yes","No") & d$Any.live %in% c("Yes","No") & !is.na(d$BMI)), "\n")
