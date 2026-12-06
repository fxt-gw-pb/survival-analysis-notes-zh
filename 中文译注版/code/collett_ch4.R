# 第 4 章延伸（取材自 Collett 第 4 章）：Cox 模型的残差、影响诊断与 PH 检验
# 运行：Rscript code/collett_ch4.R   （数字打印到屏幕，作图用数据写到 code/data/x4_*.csv）
suppressMessages(library(survival))
dia <- read.csv("code/data/dialysis.csv")
f <- coxph(Surv(time, status) ~ age + sex, data = dia, ties = "breslow")
cat("=== 透析数据：模型 ===\n"); print(round(coef(f), 3)); print(round(sqrt(diag(vcov(f))), 3))
cat("-2logL:", -2*f$loglik, "\n")
fa <- coxph(Surv(time, status) ~ age, data = dia); fs <- coxph(Surv(time, status) ~ sex, data = dia)
cat("add sex to age:", -2*fa$loglik[2] - (-2*f$loglik[2]), " add age to sex:", -2*fs$loglik[2] - (-2*f$loglik[2]), "\n")
rm <- residuals(f, "martingale"); rc <- dia$status - rm; rd <- residuals(f, "deviance")
sch <- residuals(f, "schoenfeld"); ssch <- residuals(f, "scaledsch")
sc <- residuals(f, "score"); dfb <- residuals(f, "dfbeta")
tab <- data.frame(pt = dia$patient, rC = rc, rM = rm, rD = rd)
tab$rP1 <- NA; tab$rP2 <- NA; tab$rsP1 <- NA; tab$rsP2 <- NA
ev <- which(dia$status == 1)
tab$rP1[ev] <- sch[, 1]; tab$rP2[ev] <- sch[, 2]
tab$rsP1[ev] <- ssch[, 1] - coef(f)[1]; tab$rsP2[ev] <- ssch[, 2] - coef(f)[2]
tab$rS1 <- sc[, 1]; tab$rS2 <- sc[, 2]
print(round(tab, 3))
cat("modified Cox-Snell for pt 6:", rc[6] + 1, rc[6] + log(2), "\n")
cat("sum martingale:", sum(rm), " sum schoenfeld:", colSums(sch), "\n")
cat("risk score:", round(f$linear.predictors + sum(coef(f) * f$means), 3), "\n")
# Cox-Snell 残差的累积风险
km <- survfit(Surv(rc, dia$status) ~ 1)
print(round(data.frame(r = km$time, S = km$surv, H = -log(km$surv)), 4))
# 影响：近似 delta-beta、精确 delta-beta、LD、lmax
V <- vcov(f)
exact <- t(sapply(1:13, function(i) coef(f) - coef(coxph(Surv(time, status) ~ age + sex, data = dia[-i, ], ties = "breslow"))))
LD <- rowSums((sc %*% V) * sc)
B <- sc %*% V %*% t(sc); e <- eigen(B); lmax <- abs(e$vectors[, 1])
infl <- data.frame(pt = 1:13, db_age = dfb[, 1], db_sex = dfb[, 2], ex_age = exact[, 1], ex_sex = exact[, 2], LD = LD, lmax = lmax)
print(round(infl, 4))
cat("sum lmax^2 for 2,4,13:", sum(lmax[c(2, 4, 13)]^2), "\n")
for (i in c(2, 4, 13)) { g <- coxph(Surv(time, status) ~ age + sex, data = dia[-i, ], ties = "breslow"); cat("omit", i, ":", round(coef(g), 3), " HR male vs female:", round(exp(-coef(g)[2]), 3), " HR age 50 vs 40:", round(exp(10*coef(g)[1]), 3), "\n") }
cat("full: HR male vs female", exp(-coef(f)[2]), " age 50/40:", exp(10*coef(f)[1]), "\n")
# PH：缩放 Schoenfeld 与时间的回归、时依变量
z <- cox.zph(f, transform = "identity", terms = FALSE); print(z)
for (j in 1:2) { y <- ssch[, j]; tt <- dia$time[ev]; cat("slope P (lm) for", j, ":", summary(lm(y ~ tt))$coefficients[2, 4], "\n") }
ft <- coxph(Surv(time, status) ~ age + sex + tt(age), data = dia, tt = function(x, t, ...) x * t, ties = "breslow")
fs2 <- coxph(Surv(time, status) ~ age + sex + tt(sex), data = dia, tt = function(x, t, ...) x * t, ties = "breslow")
cat("Tage: -2logL", -2*ft$loglik[2], " Tsex: -2logL", -2*fs2$loglik[2], "\n")

cat("\n=== 缓解数据：Rx + logWBC ===\n")
rem <- read.csv("code/data/remission.csv")
g <- coxph(Surv(t, d) ~ Rx + logwbc, data = rem, ties = "breslow")
rem$rM <- residuals(g, "martingale"); rem$rD <- residuals(g, "deviance"); rem$rC <- rem$d - rem$rM
rem$risk <- g$linear.predictors + sum(coef(g) * g$means)
g0 <- coxph(Surv(t, d) ~ 1, data = rem, ties = "breslow"); rem$rM0 <- residuals(g0, "martingale")
g1 <- coxph(Surv(t, d) ~ Rx, data = rem, ties = "breslow"); rem$rM1 <- residuals(g1, "martingale")
rem$wbc <- 10^rem$logwbc  # 原书 log WBC 为以 10 为底？见下方检查
dfb <- residuals(g, "dfbeta"); rem$db_rx <- dfb[, 1]; rem$db_lw <- dfb[, 2]
rem$dbs_rx <- dfb[, 1] / sqrt(vcov(g)[1, 1]); rem$dbs_lw <- dfb[, 2] / sqrt(vcov(g)[2, 2])
sc <- residuals(g, "score"); V <- vcov(g)
rem$LD <- rowSums((sc %*% V) * sc); ev <- eigen(sc %*% V %*% t(sc)); rem$lmax <- abs(ev$vectors[, 1])
rem$rank <- rank(rem$t, ties.method = "first")
ex <- t(sapply(1:42, function(i) coef(g) - coef(coxph(Surv(t, d) ~ Rx + logwbc, data = rem[-i, ], ties = "breslow"))))
rem$ex_rx <- ex[, 1]; rem$ex_lw <- ex[, 2]
write.csv(rem, "code/data/x4_remission_resid.csv", row.names = FALSE)
print(round(rem[order(-abs(rem$rD))[1:6], c("id", "t", "d", "Rx", "logwbc", "risk", "rM", "rD")], 3))
print(round(rem[order(-rem$lmax)[1:5], c("id", "t", "d", "Rx", "logwbc", "db_rx", "ex_rx", "db_lw", "LD", "lmax")], 4))
cat("coef:", coef(g), " se:", sqrt(diag(vcov(g))), "\n")
for (i in rem$id[order(-rem$lmax)[1:2]]) { h <- coxph(Surv(t, d) ~ Rx + logwbc, data = rem[rem$id != i, ], ties = "breslow"); cat("omit id", i, ":", round(coef(h), 3), " HR Rx:", round(exp(coef(h)[1]), 2), "\n") }
zz <- cox.zph(g, transform = "km"); print(zz)
ssch <- residuals(g, "scaledsch"); evt <- rem$t[rem$d == 1]
write.csv(data.frame(t = sort(evt), rx = ssch[, 1], lw = ssch[, 2]), "code/data/x4_remission_ssch.csv", row.names = FALSE)
# Cox-Snell 累积风险图数据
km <- survfit(Surv(rem$rC, rem$d) ~ 1)
write.csv(data.frame(r = km$time, H = -log(km$surv)), "code/data/x4_remission_coxsnell.csv", row.names = FALSE)
gn <- coxph(Surv(t, d) ~ Rx, data = rem, ties = "breslow"); rc2 <- rem$d - residuals(gn, "martingale")
km2 <- survfit(Surv(rc2, rem$d) ~ 1)
write.csv(data.frame(r = km2$time, H = -log(km2$surv)), "code/data/x4_remission_coxsnell_rxonly.csv", row.names = FALSE)
cat("-2logL Rx only:", -2*gn$loglik[2], " Rx+logWBC:", -2*g$loglik[2], "\n")
