# 第 7 章数值核对：参数生存模型（survreg 给出 AFT 参数化；PH 系数 = -AFT 系数 × p）
suppressMessages(library(survival))
d <- read.csv("data/remission.csv"); d$trt <- d$rx
show <- function(f) { s <- summary(f)$table; print(round(s, 3)); cat("LL =", round(f$loglik[2], 3), " scale =", round(f$scale, 4), " p = 1/scale =", round(1/f$scale, 4), "\n\n") }
cat("== 指数 AFT\n");  show(survreg(Surv(t, d) ~ trt, data = d, dist = "exponential"))
cat("== Weibull AFT\n"); fw <- survreg(Surv(t, d) ~ trt, data = d, dist = "weibull"); show(fw)
cat("PH coef trt = -a1*p =", round(-coef(fw)[2] / fw$scale, 3), "\n")
cat("== Weibull with p by trt (strata)\n"); show(survreg(Surv(t, d) ~ trt + strata(trt), data = d, dist = "weibull"))
for (cut in c(2.3, 2.5, 2.6, 2.75, 2.8, 3.0)) {
  d$w <- ifelse(d$logwbc > cut, 2, 1)
  f <- survreg(Surv(t, d) ~ w, data = d, dist = "loglogistic")
  cat("cut", cut, "n(high)=", sum(d$w == 2), " coef=", round(coef(f), 3), " scale=", round(f$scale, 3), " LL=", round(f$loglik[2], 3), "\n")
}
v <- read.csv("data/vets.csv")
cat("\n== vets Weibull (Model 1, AFT)\n"); f1 <- survreg(Surv(time, status) ~ trt + karno + diagtime + age + prior, data = v, dist = "weibull"); show(f1)
cat("PH coefs:", round(-coef(f1) / f1$scale, 3), "\n\n")
cat("== vets log-logistic\n"); show(survreg(Surv(time, status) ~ trt + karno + diagtime + age + prior, data = v, dist = "loglogistic"))
cat("== vets lognormal\n"); show(survreg(Surv(time, status) ~ trt + karno + diagtime + age + prior, data = v, dist = "lognormal"))
cat("means:", round(colMeans(v[, c("trt","karno","diagtime","age","prior")]), 3), "\n")

cat("\n== 缓解数据（仅 TRT）不同分布的 AIC（R 的对数似然尺度）\n")
for (dist in c("exponential", "weibull", "loglogistic", "lognormal")) {
  f <- survreg(Surv(t, d) ~ trt, data = d, dist = dist)
  k <- length(coef(f)) + ifelse(dist == "exponential", 0, 1)
  cat(sprintf("%-12s k=%d LL=%.3f AIC=%.2f\n", dist, k, f$loglik[2], -2 * f$loglik[2] + 2 * k))
}
cat("\n== Poisson 回归（log 人时作 offset）与指数 PH 模型\n")
print(round(coef(glm(d ~ trt + offset(log(t)), family = poisson, data = d)), 3))
cat("\n== 中、高 WBC 两组（n=31）log-logistic AFT\n")
s <- subset(d, logwbc > 2.3); s$wbccat <- ifelse(s$logwbc > 3.0, 2, 1)
fl <- survreg(Surv(t, d) ~ wbccat, data = s, dist = "loglogistic"); show(fl)
