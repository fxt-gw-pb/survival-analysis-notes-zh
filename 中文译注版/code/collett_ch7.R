# 第 7 章延伸（取材自 Collett 第 5–7 章）：指数模型的闭式估计、Weibull PH/AFT 换算、百分位数、
# 参数模型的残差、观察与拟合生存函数、影响诊断、Weibull 形状参数相等的检验、Cox 与 Weibull 的效率比较。
# 运行：Rscript code/collett_ch7.R   （作图数据写入 code/data/x7_*.csv）
suppressMessages(library(survival))
rem <- read.csv("code/data/remission.csv")
cat("=== (1) 指数模型的闭式估计：缓解数据 ===\n")
for (g in c(1, 0)) { s <- rem[rem$rx == g, ]; r <- sum(s$d); T <- sum(s$t); lam <- r/T
  med <- log(2)/lam; cat(sprintf("rx=%d: r=%d T=%d lambda=%.5f se=%.5f median=%.2f CI=(%.2f, %.2f)\n", g, r, T, lam, lam/sqrt(r), med, med*exp(-1.96/sqrt(r)), med*exp(1.96/sqrt(r)))) }
r1 <- sum(rem$d[rem$rx==1]); T1 <- sum(rem$t[rem$rx==1]); r2 <- sum(rem$d[rem$rx==0]); T2 <- sum(rem$t[rem$rx==0])
psi <- (r2/T2)/(r1/T1); se <- sqrt(1/r1 + 1/r2)
cat(sprintf("rate ratio placebo/treat = %.3f, se(log)=%.4f, CI=(%.2f, %.2f)\n", psi, se, psi*exp(-1.96*se), psi*exp(1.96*se)))
e <- survreg(Surv(t, d) ~ Rx, data = rem, dist = "exponential"); cat("survreg exp: coef", coef(e), " HR=", exp(-coef(e)[2]), " se=", sqrt(vcov(e)[2,2]), "\n")

cat("\n=== (2) 卵巢癌数据：Weibull PH 与 AFT ===\n")
o <- ovarian; o$Age <- floor(o$age); o$Treat <- o$rx; o$id <- seq_len(nrow(o))
c2 <- function(fit, dat) -2*fit$loglik[length(fit$loglik)] - 2*sum(dat$fustat*log(dat$futime))
w <- survreg(Surv(futime, fustat) ~ Age + Treat, data = o, dist = "weibull")
mu <- coef(w)[1]; al <- coef(w)[2:3]; sg <- w$scale
V <- vcov(w)  # 顺序：(Intercept), Age, Treat, Log(scale)
# 把 log(scale) 的方差换成 scale 的：var(sigma) = sigma^2 var(log sigma)，cov(alpha, sigma) = sigma cov(alpha, log sigma)
for (j in 2:3) { va <- V[j,j]; vs <- sg^2*V[4,4]; cv <- sg*V[j,4]; a <- al[j-1]
  vb <- (sg^2*va + a^2*vs - 2*a*sg*cv)/sg^4
  cat(sprintf("%s: alpha=%.4f se=%.4f  beta=-alpha/sigma=%.4f se(beta)=%.4f\n", names(al)[j-1], a, sqrt(va), -a/sg, sqrt(vb))) }
cat("Collett -2logL:", c2(w, o), "\n")
for (tr in 1:2) { nd <- data.frame(Age = 60, Treat = tr)
  q <- predict(w, newdata = nd, type = "uquantile", p = 0.5, se.fit = TRUE)
  cat(sprintf("Age 60, Treat %d: median=%.1f CI=(%.1f, %.1f)\n", tr, exp(q$fit), exp(q$fit - 1.96*q$se.fit), exp(q$fit + 1.96*q$se.fit))) }
cat("time ratio (combined vs single):", exp(al[2]), " CI:", exp(al[2] + c(-1.96,1.96)*sqrt(V[3,3])), "\n")
cat("HR single vs combined:", exp(al[2]/sg), "\n")
wa <- survreg(Surv(futime, fustat) ~ Age, data = o, dist = "weibull"); cat("LR Treat:", c2(wa, o) - c2(w, o), "\n")
# Cox 对照
cx <- coxph(Surv(futime, fustat) ~ Age + Treat, data = o, ties = "breslow"); print(round(summary(cx)$coefficients[, c(1, 3)], 4))
ll <- survreg(Surv(futime, fustat) ~ Age + Treat, data = o, dist = "loglogistic"); ln <- survreg(Surv(futime, fustat) ~ Age + Treat, data = o, dist = "lognormal")
cat("-2logL (Collett) Weibull/loglogistic/lognormal:", c2(w, o), c2(ll, o), c2(ln, o), "\n")
cat("loglogistic alpha:", coef(ll), " sigma:", ll$scale, " PO coef (=-alpha/sigma):", -coef(ll)[2:3]/ll$scale, "\n")

cat("\n=== (3) 残差：标准化残差与 Cox-Snell 残差 ===\n")
lp <- predict(w, type = "lp"); rS <- (log(o$futime) - lp)/sg; rC <- exp(rS); rM <- o$fustat - rC
rD <- sign(rM)*sqrt(-2*(rM + o$fustat*log(ifelse(o$fustat==1, o$fustat - rM, 1))))
out <- data.frame(id = o$id, time = o$futime, status = o$fustat, Age = o$Age, Treat = o$Treat, rS = rS, rC = rC, rM = rM, rD = rD,
                  eta = -al[1]/sg*o$Age - al[2]/sg*o$Treat)
print(round(out[order(out$time), ], 3))
km <- survfit(Surv(rC, o$fustat) ~ 1)
write.csv(data.frame(r = km$time, H = -log(km$surv)), "code/data/x7_ovarian_coxsnell.csv", row.names = FALSE)
write.csv(out, "code/data/x7_ovarian_resid.csv", row.names = FALSE)
# Weibull 拟合生存函数（按风险评分分三组），供作图
lam <- exp(-mu/sg); gam <- 1/sg
tt <- 0:1230
out$grp <- cut(rank(out$eta, ties.method = "first"), c(0, 9, 18, 26), labels = 1:3)
print(table(out$grp, out$status))
fitS <- sapply(1:3, function(g) { e <- out$eta[out$grp == g]; rowMeans(sapply(e, function(x) exp(-exp(x)*lam*tt^gam))) })
write.csv(data.frame(t = tt, g1 = fitS[,1], g2 = fitS[,2], g3 = fitS[,3]), "code/data/x7_ovarian_fitted.csv", row.names = FALSE)
for (g in 1:3) { s <- survfit(Surv(time, status) ~ 1, data = out[out$grp == g, ])
  write.csv(data.frame(t = c(0, s$time), S = c(1, s$surv), n.event = c(0, s$n.event)), sprintf("code/data/x7_ovarian_km%d.csv", g), row.names = FALSE) }

cat("\n=== (4) 影响：逐个删去后的 Weibull PH 系数 ===\n")
infl <- t(sapply(o$id, function(i) { f <- survreg(Surv(futime, fustat) ~ Age + Treat, data = o[o$id != i, ], dist = "weibull"); -coef(f)[2:3]/f$scale }))
b0 <- -al/sg; d <- sweep(infl, 2, b0)
top <- order(-abs(d[,2]))[1:5]; print(round(cbind(id = top, time = o$futime[top], status = o$fustat[top], Age = o$Age[top], Treat = o$Treat[top], infl[top,], HR_comb = exp(infl[top,2])), 3))
topa <- order(-abs(d[,1]))[1:3]; print(round(cbind(id = topa, time = o$futime[topa], Age = o$Age[topa], infl[topa,]), 3))
cat("full HR combined vs single:", exp(b0[2]), "\n")

cat("\n=== (5) Weibull 形状参数是否相等（PH 检验）===\n")
f1 <- survreg(Surv(futime, fustat) ~ Age, data = o[o$Treat == 1, ], dist = "weibull")
f2 <- survreg(Surv(futime, fustat) ~ Age, data = o[o$Treat == 2, ], dist = "weibull")
sep <- c2(f1, o[o$Treat == 1, ]) + c2(f2, o[o$Treat == 2, ])
cat("separate:", c2(f1, o[o$Treat == 1, ]), c2(f2, o[o$Treat == 2, ]), sep, " common:", c2(w, o), " diff:", c2(w, o) - sep,
    " P:", pchisq(c2(w, o) - sep, 1, lower.tail = FALSE), " shapes:", 1/f1$scale, 1/f2$scale, "\n")

cat("\n=== (6) 缓解数据：Cox 与 Weibull 的效率比较（Rx + logWBC）===\n")
cx <- coxph(Surv(t, d) ~ Rx + logwbc, data = rem, ties = "breslow"); print(round(summary(cx)$coefficients[, c(1, 3)], 4))
wr <- survreg(Surv(t, d) ~ Rx + logwbc, data = rem, dist = "weibull"); V <- vcov(wr); sg <- wr$scale
for (j in 2:3) { a <- coef(wr)[j]; vb <- (sg^2*V[j,j] + a^2*sg^2*V[4,4] - 2*a*sg*sg*V[j,4])/sg^4; cat(sprintf("Weibull PH %s: beta=%.4f se=%.4f\n", names(coef(wr))[j], -a/sg, sqrt(vb))) }
cat("Weibull shape:", 1/sg, "\n")
cat("\n=== (7) Weibull AFT 时间比：缓解数据只含 Rx ===\n")
w1 <- survreg(Surv(t, d) ~ Rx, data = rem, dist = "weibull"); cat("alpha:", coef(w1), " sigma:", w1$scale, " time ratio treat/placebo:", exp(-coef(w1)[2]), "\n")
l1 <- survreg(Surv(t, d) ~ Rx, data = rem, dist = "loglogistic"); cat("loglogistic time ratio:", exp(-coef(l1)[2]), "\n")
