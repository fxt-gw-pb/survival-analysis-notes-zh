# 第 3 章延伸（取材自 Collett 第 3 章）：结的处理、score 检验与 log-rank、建模策略、非线性、因子对比、基线函数
# 运行：Rscript code/collett_ch3.R
suppressMessages(library(survival))
rem <- read.csv("code/data/remission.csv")
cat("=== (1) 结的三种处理：remission, Rx + logWBC ===\n")
for (m in c("breslow", "efron", "exact")) {
  f <- coxph(Surv(t, d) ~ Rx + logwbc, data = rem, ties = m)
  cat(sprintf("%-8s Rx: %.4f (se %.4f)  logWBC: %.4f (se %.4f)  -2logL=%.3f\n", m,
      coef(f)[1], sqrt(vcov(f)[1,1]), coef(f)[2], sqrt(vcov(f)[2,2]), -2*f$loglik[2]))
}
cat("\n=== (2) 只含 Rx 的模型：三种检验 vs log-rank ===\n")
print(survdiff(Surv(t, d) ~ Rx, data = rem)$chisq)
for (m in c("breslow", "efron", "exact")) {
  f <- coxph(Surv(t, d) ~ Rx, data = rem, ties = m)
  s <- summary(f)
  cat(sprintf("%-8s b=%.4f  HR=%.3f  LR=%.3f  Wald=%.3f  Score=%.3f  -2logL0=%.3f -2logL1=%.3f\n", m, coef(f), exp(coef(f)),
              s$logtest[1], s$waldtest[1], s$sctest[1], -2*f$loglik[1], -2*f$loglik[2]))
}

cat("\n=== (3) vets：建模策略的 -2logL 表 ===\n")
vet <- veteran
vet$celltype <- relevel(vet$celltype, ref = "squamous")
vet$prior <- as.integer(vet$prior == 10)   # 0/1
vet$trt <- as.integer(vet$trt == 2)        # 1 = test drug
m2 <- function(fml) { f <- coxph(fml, data = vet, ties = "breslow"); c(m2ll = -2*f$loglik[2], df = length(coef(f))) }
cands <- c("1", "karno", "celltype", "diagtime", "age", "prior")
for (v in cands) { r <- m2(as.formula(paste("Surv(time, status) ~", v))); cat(sprintf("%-12s %8.3f  df=%d\n", v, r[1], r[2])) }
cat("-- step 2: karno + celltype, 各删一个 --\n")
for (fm in c("karno + celltype", "karno", "celltype")) { r <- m2(as.formula(paste("Surv(time, status) ~", fm))); cat(sprintf("%-30s %8.3f df=%d\n", fm, r[1], r[2])) }
cat("-- step 3: 在 karno + celltype 上逐个加入 --\n")
for (v in c("diagtime", "age", "prior")) { r <- m2(as.formula(paste("Surv(time, status) ~ karno + celltype +", v))); cat(sprintf("+ %-10s %8.3f\n", v, r[1])) }
cat("-- step 4: 加入治疗与交互 --\n")
for (fm in c("karno + celltype + trt", "karno + celltype + trt + trt:karno", "karno + celltype + trt + trt:celltype", "trt")) {
  r <- m2(as.formula(paste("Surv(time, status) ~", fm))); cat(sprintf("%-40s %8.3f df=%d\n", fm, r[1], r[2])) }
f_t <- coxph(Surv(time, status) ~ karno + celltype + trt, data = vet, ties = "breslow")
print(summary(f_t)$coefficients[, c(1, 2, 3, 5)])
f_t0 <- coxph(Surv(time, status) ~ trt, data = vet, ties = "breslow"); print(summary(f_t0)$coefficients)
cat("AIC (a=2) 与 Collett 的 a=3：\n")
for (fm in c("karno", "karno + celltype", "karno + celltype + diagtime", "karno + celltype + age", "karno + celltype + prior", "karno + celltype + trt")) {
  f <- coxph(as.formula(paste("Surv(time, status) ~", fm)), data = vet, ties = "breslow"); q <- length(coef(f)); l <- -2*f$loglik[2]
  cat(sprintf("%-32s q=%d -2logL=%.3f AIC2=%.3f AIC3=%.3f\n", fm, q, l, l + 2*q, l + 3*q)) }

cat("\n=== (4) 因子的对比：celltype 各水平 HR 与非参照水平之间的比较 ===\n")
f <- coxph(Surv(time, status) ~ karno + celltype, data = vet, ties = "breslow")
print(round(cbind(b = coef(f), se = sqrt(diag(vcov(f)))), 4)); print(round(vcov(f)[2:4, 2:4], 5))
b <- coef(f); V <- vcov(f)
d <- b["celltypeadeno"] - b["celltypesmallcell"]; se <- sqrt(V["celltypeadeno","celltypeadeno"] + V["celltypesmallcell","celltypesmallcell"] - 2*V["celltypeadeno","celltypesmallcell"])
cat(sprintf("adeno vs smallcell: d=%.4f se=%.4f HR=%.3f CI=(%.3f, %.3f)\n", d, se, exp(d), exp(d - 1.96*se), exp(d + 1.96*se)))
vet2 <- vet; vet2$celltype <- relevel(vet2$celltype, ref = "smallcell")
print(round(summary(coxph(Surv(time, status) ~ karno + celltype, data = vet2, ties = "breslow"))$coefficients, 4))
cat(sprintf("karno 每增加 10 分：HR=%.3f CI=(%.3f, %.3f)\n", exp(10*b["karno"]), exp(10*(b["karno"] - 1.96*sqrt(V[1,1]))), exp(10*(b["karno"] + 1.96*sqrt(V[1,1])))))

cat("\n=== (5) 非线性检查：karno ===\n")
q <- quantile(vet$karno, c(.25, .5, .75)); print(q)
vet$kgrp <- cut(vet$karno, c(-Inf, 40, 60, 75, Inf), labels = 1:4); print(table(vet$kgrp))
vet$kscore <- as.integer(vet$kgrp)
for (fm in c("celltype", "celltype + karno", "celltype + karno + I(karno^2)", "celltype + kgrp", "celltype + kscore")) {
  ff <- coxph(as.formula(paste("Surv(time, status) ~", fm)), data = vet, ties = "breslow"); cat(sprintf("%-32s %8.3f df=%d\n", fm, -2*ff$loglik[2], length(coef(ff)))) }
fk <- coxph(Surv(time, status) ~ celltype + kgrp, data = vet, ties = "breslow"); print(round(coef(fk)[4:6], 4))

cat("\n=== (6) 基线函数：remission, Rx + logWBC, Breslow ===\n")
f <- coxph(Surv(t, d) ~ Rx + logwbc, data = rem, ties = "breslow")
H0 <- basehaz(f, centered = FALSE); H0 <- H0[!duplicated(H0$hazard), ]
print(round(head(H0, 20), 4))
mw <- mean(rem$logwbc); cat("mean logWBC =", mw, "\n")
for (rx in 0:1) { S <- exp(-H0$hazard * exp(coef(f)[1]*rx + coef(f)[2]*mw)); med <- H0$time[which(S < 0.5)[1]]
  cat(sprintf("Rx=%d at mean logWBC: median = %s\n", rx, med)) }
sf <- survfit(f, newdata = data.frame(Rx = 0:1, logwbc = mw), ctype = 1, stype = 2); print(summary(sf)$table)
