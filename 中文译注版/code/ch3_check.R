# 第 3 章数值核对：缓解数据的三个 Cox 模型（Rx: 1=安慰剂, 0=治疗；Stata 默认 Breslow 处理结）
suppressMessages(library(survival))
dd <- file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "data")
rem <- read.csv(file.path(dd, "remission.csv"))
show <- function(f) {
  s <- summary(f)
  print(round(cbind(coef = coef(f), se = sqrt(diag(vcov(f))), z = s$coefficients[, "z"],
                    p = s$coefficients[, "Pr(>|z|)"], HR = exp(coef(f)), s$conf.int[, 3:4, drop = FALSE]), 4))
  cat("logLik =", round(f$loglik[2], 3), "  -2lnL =", round(-2 * f$loglik[2], 3), "\n\n")
}
m1 <- coxph(Surv(t, d) ~ Rx, data = rem, ties = "breslow"); show(m1)
m2 <- coxph(Surv(t, d) ~ Rx + logwbc, data = rem, ties = "breslow"); show(m2)
m3 <- coxph(Surv(t, d) ~ Rx * logwbc, data = rem, ties = "breslow"); show(m3)
m0 <- coxph(Surv(t, d) ~ logwbc, data = rem, ties = "breslow"); show(m0)
cat("LR interaction:", round(2 * (m3$loglik[2] - m2$loglik[2]), 3), "\n")
cat("LR Rx | logWBC:", round(2 * (m2$loglik[2] - m0$loglik[2]), 3), "\n")
V <- vcov(m3); b <- coef(m3)
for (w in c(2, 4)) {
  l <- b[1] + w * b[3]; v <- V[1, 1] + w^2 * V[3, 3] + 2 * w * V[1, 3]
  cat("logWBC", w, "HR", round(exp(l), 4), "CI", round(exp(l + c(-1, 1) * 1.96 * sqrt(v)), 4), "\n")
}
cat("mean logWBC =", mean(rem$logwbc), "\n")
cat("== 测验 3：加入性别 ==\n")
show(coxph(Surv(t, d) ~ Rx + sex + logwbc + Rx:sex + Rx:logwbc, data = rem, ties = "breslow"))
show(coxph(Surv(t, d) ~ Rx + sex + logwbc + Rx:sex, data = rem, ties = "breslow"))
show(coxph(Surv(t, d) ~ Rx + sex + logwbc, data = rem, ties = "breslow"))
cat("== 练习 2：vets ==\n")
vet <- survival::veteran
vet$adeno <- as.integer(vet$celltype == "adeno"); vet$small <- as.integer(vet$celltype == "smallcell")
vet$squam <- as.integer(vet$celltype == "squamous")
show(coxph(Surv(time, status) ~ trt + adeno + small + squam + karno + diagtime + age + prior, data = vet, ties = "breslow"))
