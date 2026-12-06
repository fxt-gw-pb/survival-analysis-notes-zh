# 第 7 章延伸（取材自 Collett 第 9 章）：区间删失数据——Turnbull 估计与 Weibull 区间删失模型
# 运行：Rscript code/collett_ch7_ic.R
suppressMessages(library(survival))
br <- read.csv("code/data/breast_retraction.csv")
br$L <- ifelse(br$left == 0, NA, br$left); br$R <- br$right
cat("left-censored:", sum(br$left == 0), " right-censored:", sum(is.na(br$right)), " confined:", sum(br$left > 0 & !is.na(br$right)), "\n")
w0 <- survreg(Surv(L, R, type = "interval2") ~ 1, data = br, dist = "weibull")
w1 <- survreg(Surv(L, R, type = "interval2") ~ treat, data = br, dist = "weibull")
cat("Weibull -2logL null:", -2*w0$loglik[1], " +treat:", -2*w1$loglik[2], " diff:", -2*w0$loglik[1] + 2*w1$loglik[2], "\n")
V <- vcov(w1); a <- coef(w1)[2]; s <- w1$scale
vb <- (s^2*V[2,2] + a^2*s^2*V[3,3] - 2*a*s*s*V[2,3])/s^4; b <- -a/s
cat(sprintf("Weibull PH: beta=%.4f se=%.4f HR=%.3f CI=(%.2f, %.2f) shape=%.3f; time ratio=%.3f\n", b, sqrt(vb), exp(b), exp(b - 1.96*sqrt(vb)), exp(b + 1.96*sqrt(vb)), 1/s, exp(a)))
for (tr in 0:1) { q <- predict(w1, newdata = data.frame(treat = tr), type = "quantile", p = 0.5); cat("Weibull median treat", tr, ":", round(q, 1), "\n") }
# 忽略区间删失：取区间右端（或中点）当作确切时间
br$tmid <- ifelse(is.na(br$R), br$left, ifelse(br$left == 0, br$R/2, (br$left + br$R)/2)); br$ev <- as.integer(!is.na(br$R))
br$tright <- ifelse(is.na(br$R), br$left, br$R)
for (v in c("tmid", "tright")) { f <- coxph(Surv(br[[v]], ev) ~ treat, data = br, ties = "breslow"); cat(sprintf("Cox on %s: b=%.4f se=%.4f HR=%.3f\n", v, coef(f), sqrt(vcov(f)), exp(coef(f)))) }
# Turnbull 非参数估计
tb <- survfit(Surv(L, R, type = "interval2") ~ treat, data = br)
for (k in 1:2) { sk <- tb[k]; d <- data.frame(t = sk$time, S = sk$surv); write.csv(d, sprintf("code/data/x7_turnbull_%d.csv", k - 1), row.names = FALSE) }
print(summary(tb, times = c(10, 20, 30, 40)))
# Weibull 拟合曲线，供作图
tt <- seq(0, 60, 0.5)
fitW <- sapply(0:1, function(tr) { lp <- coef(w1)[1] + coef(w1)[2]*tr; exp(-exp((log(pmax(tt, 1e-9)) - lp)/s)) })
write.csv(data.frame(t = tt, S0 = fitW[,1], S1 = fitW[,2]), "code/data/x7_ic_weibull.csv", row.names = FALSE)
