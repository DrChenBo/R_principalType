suppressPackageStartupMessages({library(medicaldata); library(dplyr)})
data(opt)
opt2 <- filter(opt, EDC.necessary. != "   ") %>%
  mutate(Completed.EDC = trimws(if_else(EDC.necessary. == "No ", "No", Completed.EDC)))

yes_no_to01 <- function(x) { x <- trimws(as.character(x)); out <- rep(NA_real_, length(x)); out[x=="Yes"] <- 1; out[x=="No"] <- 0; out }

d <- opt2 %>% mutate(
  TrtA = as.numeric(Group == "T"),
  S = as.numeric(Completed.EDC == "Yes"),
  Y = V5.PD.avg,
  Birth.outcome = trimws(Birth.outcome),
  Preg.ended...37.wk = trimws(Preg.ended...37.wk),
  Use.Alc = yes_no_to01(Use.Alc), Drug.Add = yes_no_to01(Drug.Add),
  Black = yes_no_to01(Black), Nat.Am = yes_no_to01(Nat.Am), Asian = yes_no_to01(Asian), Hisp = yes_no_to01(Hisp),
  Age = as.numeric(Age), BMI = as.numeric(BMI),
  Any.live.ptb.sb.sp.ab.in.ab = yes_no_to01(Any.live.ptb.sb.sp.ab.in.ab),
  Gest.diab = yes_no_to01(Gest.diab), BL.PD.avg = as.numeric(BL.PD.avg)
) %>% filter(Birth.outcome == "Live birth") %>%
  select(TrtA, S, Y, Birth.outcome, Preg.ended...37.wk, Use.Alc, Drug.Add, Black, Nat.Am, Asian, Hisp, Age, BMI,
         Any.live.ptb.sb.sp.ab.in.ab, Gest.diab, BL.PD.avg)

cat("filter 后行数:", nrow(d), "\n")
cat("Y 缺失:", sum(is.na(d$Y)), " S 缺失:", sum(is.na(d$S)), "\n")
cat("na.omit 后行数:", nrow(na.omit(d)), "\n\n")

dd <- na.omit(d)
cat("TrtA x S 交叉表:\n"); print(table(TrtA = dd$TrtA, S = dd$S))
cat("\nY 缺失按 S 分组:\n"); print(tapply(is.na(d$Y), d$S, sum))
cat("\n各格 Y 均值/SD/n:\n")
print(dd %>% group_by(TrtA, S) %>% summarise(n = n(), meanY = mean(Y), sdY = sd(Y), .groups="drop"))

# 全样本 ITT
m1 <- mean(dd$Y[dd$TrtA==1]); m0 <- mean(dd$Y[dd$TrtA==0])
p1 <- mean(dd$S[dd$TrtA==1]); p0 <- mean(dd$S[dd$TrtA==0])
cat("\nITT_Y =", m1-m0, " ITT_D =", p1-p0, " Wald CACE =", (m1-m0)/(p1-p0), "\n")
cat("p1 =", p1, " p0 =", p0, "\n")

# 协变量稀疏度
cat("\n协变量分布（稀疏检查）:\n")
for (v in c("Use.Alc","Drug.Add","Black","Nat.Am","Asian","Hisp","Gest.diab","Any.live.ptb.sb.sp.ab.in.ab")) {
  cat(sprintf("%-28s %s\n", v, paste(names(table(dd[[v]])), table(dd[[v]]), sep=":", collapse="  ")))
}
