# 第 7 章延伸（取材自 Collett 第 9 章）：溃疡复发数据——忽略区间删失的 Cox、12 个月的 cloglog 二分类模型、两时段离散时间模型
# 运行：Rscript code/collett_ch7_ulcer.R
suppressMessages(library(survival))
u <- read.csv("code/data/ulcer.csv"); u$Treat <- as.integer(u$treat == "B"); u$Dur <- u$dur - 1; u$rec <- as.integer(u$result == 2)
cat("recurrences:", u$id[u$rec == 1], "\n")
c1 <- coxph(Surv(time, rec) ~ Treat, data = u, ties = "breslow"); cat(sprintf("Cox (忽略区间删失): b=%.3f se=%.3f HR=%.2f\n", coef(c1), sqrt(vcov(c1)), exp(coef(c1))))
cat("Cox -2logL null / Treat:", -2*c1$loglik, "\n")
cat("\n--- 12 个月内是否复发：cloglog 二分类 ---\n")
for (fm in c("1", "Dur", "Age", "Treat", "Dur + Age + Treat")) { f <- glm(as.formula(paste("rec ~", sub("Age", "age", fm))), family = binomial(link = "cloglog"), data = u); cat(sprintf("%-20s deviance=%.3f df=%d\n", fm, deviance(f), f$df.residual)) }
g <- glm(rec ~ Treat, family = binomial(link = "cloglog"), data = u); print(round(summary(g)$coefficients[, 1:2], 3))
b <- coef(g); se <- sqrt(vcov(g)[2,2]); cat(sprintf("HR=%.2f CI=(%.2f, %.2f)\n", exp(b[2]), exp(b[2]-1.96*se), exp(b[2]+1.96*se)))
SA <- exp(-exp(b[1])); SB <- SA^exp(b[2]); cat(sprintf("P(no recurrence by 12) A=%.3f B=%.3f; P(recurrence) A=%.3f B=%.3f\n", SA, SB, 1-SA, 1-SB))
lg <- glm(rec ~ Treat, family = binomial, data = u); cat(sprintf("logistic: b=%.3f OR=%.2f\n", coef(lg)[2], exp(coef(lg)[2])))
cat("\n--- 两个时段的离散时间模型（个人—时段数据，cloglog，无截距）---\n")
p1 <- data.frame(u, period = 1, R = as.integer(u$rec == 1 & u$time <= 6))
p2 <- u[!(u$rec == 1 & u$time <= 6) & u$time > 6, ]; p2 <- data.frame(p2, period = 2, R = p2$rec)
pp <- rbind(p1, p2); pp$period <- factor(pp$period); cat("rows:", nrow(p1), "+", nrow(p2), "=", nrow(pp), "  R=1 in period 2:", p2$id[p2$R == 1], "\n")
for (fm in c("period", "period + age", "period + Dur", "period + Treat", "period + age + Dur + Treat")) { f <- glm(as.formula(paste("R ~ 0 +", fm)), family = binomial(link = "cloglog"), data = pp); cat(sprintf("%-30s deviance=%.3f df=%d\n", fm, deviance(f), f$df.residual)) }
d <- glm(R ~ 0 + period + Treat, family = binomial(link = "cloglog"), data = pp); print(round(summary(d)$coefficients[, 1:2], 3))
eh <- function(z) 1 - exp(-exp(z)); cf <- coef(d)
fit <- rbind(A = c(eh(cf[1]), eh(cf[2])), B = c(eh(cf[1] + cf[3]), eh(cf[2] + cf[3])))
obs <- rbind(A = c(mean(p1$R[p1$Treat == 0]), mean(p2$R[p2$Treat == 0])), B = c(mean(p1$R[p1$Treat == 1]), mean(p2$R[p2$Treat == 1])))
print(round(cbind(fit, obs), 3))
cat(sprintf("P(recurrence within 12 months): A=%.3f B=%.3f\n", fit[1,1] + fit[1,2]*(1-fit[1,1]), fit[2,1] + fit[2,2]*(1-fit[2,1])))
