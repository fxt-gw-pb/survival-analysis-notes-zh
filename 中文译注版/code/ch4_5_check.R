# 第 4、5 章数值核对（Breslow 处理结，与原书 Stata 输出一致）
suppressMessages(library(survival))
dd <- file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "data")
rem <- read.csv(file.path(dd, "remission.csv"))
rem$lwbc3 <- cut(rem$logwbc, c(-Inf, 2.30, 3.00, Inf), labels = c("low", "med", "high"))
co <- function(f) { s <- summary(f)$coefficients; print(round(s, 3)); cat("logLik =", round(f$loglik[2], 3), "\n") }
# Harrell-Lee：Schoenfeld 残差与失效时间秩的相关（Pearson）
hl <- function(f, data) {
  r <- residuals(f, type = "schoenfeld"); r <- as.matrix(r)
  tt <- as.numeric(rownames(r)); rk <- rank(tt)
  sapply(seq_len(ncol(r)), function(j) cor.test(r[, j], rk)$p.value)
}
cat("== 第 4 章：GOF ==\n")
f2 <- coxph(Surv(t, d) ~ Rx + logwbc, data = rem, ties = "breslow"); co(f2)
cat("Harrell-Lee P(PH):", round(hl(f2), 3), "\n"); print(cox.zph(f2, transform = "rank"))
f3 <- coxph(Surv(t, d) ~ Rx + logwbc + sex, data = rem, ties = "breslow"); co(f3)
cat("Harrell-Lee P(PH):", round(hl(f3), 3), "\n"); print(cox.zph(f3, transform = "rank"))
cat("== 第 4 章：扩展 Cox，heaviside g(t)=I(t>=7) ==\n")
sp <- survSplit(Surv(t, d) ~ ., data = rem, cut = 7, episode = "per")
sp$g <- as.integer(sp$per == 2)
e3 <- coxph(Surv(tstart, t, d) ~ Rx + logwbc + sex + Rx:g + logwbc:g + sex:g, data = sp, ties = "breslow")
cat("LR (3 df) =", round(2 * (e3$loglik[2] - f3$loglik[2]), 3), " p =",
    signif(1 - pchisq(2 * (e3$loglik[2] - f3$loglik[2]), 3), 3), "\n"); co(e3)
es <- coxph(Surv(tstart, t, d) ~ Rx + logwbc + sex + sex:g, data = sp, ties = "breslow"); co(es)
cat("LR sex*g (1 df) =", round(2 * (es$loglik[2] - f3$loglik[2]), 3), "\n")
et <- coxph(Surv(t, d) ~ Rx + logwbc + sex + tt(sex), data = rem, ties = "breslow", tt = function(x, t, ...) x * t); co(et)
cat("== 第 4 章：log WBC 分组均值 ==\n"); print(round(tapply(rem$logwbc, rem$lwbc3, mean), 2))
cat("== 第 5 章：按性别分层 ==\n")
s1 <- coxph(Surv(t, d) ~ logwbc + Rx + strata(sex), data = rem, ties = "breslow"); co(s1)
s0 <- coxph(Surv(t, d) ~ logwbc + strata(sex), data = rem, ties = "breslow"); co(s0)
cat("LR Rx =", round(2 * (s1$loglik[2] - s0$loglik[2]), 3), "\n")
for (g in c(1, 0)) { cat("sex =", g, "\n"); fg <- coxph(Surv(t, d) ~ logwbc + Rx, data = subset(rem, sex == g), ties = "breslow"); co(fg); cat("P(PH):", round(hl(fg), 3), "\n") }
si <- coxph(Surv(t, d) ~ logwbc + Rx + sex:logwbc + sex:Rx + strata(sex), data = rem, ties = "breslow"); co(si)
cat("LR no-interaction (2 df) =", round(2 * (si$loglik[2] - s1$loglik[2]), 3), "\n")
cat("== 第 5 章：vets ==\n")
v <- survival::veteran
v$large <- as.integer(v$celltype == "large"); v$adeno <- as.integer(v$celltype == "adeno")
v$small <- as.integer(v$celltype == "smallcell"); v$psbin <- as.integer(v$karno >= 60)
vf <- coxph(Surv(time, status) ~ trt + large + adeno + small + karno + diagtime + age + prior, data = v, ties = "breslow"); co(vf)
cat("Harrell-Lee P(PH):", round(hl(vf), 3), "\n")
vf2 <- coxph(Surv(time, status) ~ trt + small + karno + diagtime + age + prior, data = v, ties = "breslow"); co(vf2)
cat("Harrell-Lee P(PH):", round(hl(vf2), 3), "\n")
v$Z <- interaction(v$celltype, v$psbin)
vs <- coxph(Surv(time, status) ~ trt + age + strata(Z), data = v, ties = "breslow"); co(vs)
vi <- coxph(Surv(time, status) ~ (trt + age) * (large + adeno + small + psbin + large:psbin + adeno:psbin + small:psbin) -
              (large + adeno + small + psbin + large:psbin + adeno:psbin + small:psbin) + strata(Z), data = v, ties = "breslow")
cat("interaction logLik =", round(vi$loglik[2], 3), " LR (14 df) =", round(2 * (vi$loglik[2] - vs$loglik[2]), 3),
    " p =", round(1 - pchisq(2 * (vi$loglik[2] - vs$loglik[2]), 14), 3), "\n")
v$SZ <- interaction(v$small, v$psbin)
vz <- coxph(Surv(time, status) ~ trt + diagtime + age + prior + strata(SZ), data = v, ties = "breslow"); co(vz)
vzi <- coxph(Surv(time, status) ~ (trt + diagtime + age + prior) * (small + psbin + small:psbin) -
               (small + psbin + small:psbin) + strata(SZ), data = v, ties = "breslow"); co(vzi)
cat("LR (12 df) =", round(2 * (vzi$loglik[2] - vz$loglik[2]), 3), " p =", round(1 - pchisq(2 * (vzi$loglik[2] - vz$loglik[2]), 12), 3), "\n")
print(table(v$Z)); print(table(v$SZ))
