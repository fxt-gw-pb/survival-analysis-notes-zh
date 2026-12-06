# Collett 第 11 章及第 10 章相关的延伸计算：信息性删失的敏感性分析、协变量调整与标准误、风险比不可压缩性的模拟、
# 分层 Cox 的 score 检验与分层 log-rank、样本量的 Simpson 公式。运行：Rscript code/collett_ch11.R
suppressMessages(library(survival))
rem <- read.csv("code/data/remission.csv")
cat("=== (1) 信息性删失的敏感性分析：缓解数据 Rx + logWBC ===\n")
show <- function(dat, lab) { f <- coxph(Surv(t, d) ~ Rx + logwbc, data = dat, ties = "breslow"); s <- summary(f)$coefficients
  cat(sprintf("%-28s Rx b=%.3f se=%.3f HR=%.2f (%.2f, %.2f)  P=%.4f\n", lab, s[1,1], s[1,3], exp(s[1,1]), exp(s[1,1]-1.96*s[1,3]), exp(s[1,1]+1.96*s[1,3]), s[1,5])) }
show(rem, "原分析")
w <- rem; w$d[w$d == 0] <- 1; show(w, "最坏：删失者在删失时即复发")
b <- rem; b$t[b$d == 0] <- max(rem$t[rem$d == 1]) + 1; show(b, "最好：删失者活过最长时间")
cat("删失人数：治疗组", sum(rem$d[rem$rx == 1] == 0), " 安慰剂组", sum(rem$d[rem$rx == 0] == 0), "\n")
g <- glm(I(1 - d) ~ logwbc, family = binomial, data = rem[rem$rx == 1, ]); print(round(summary(g)$coefficients, 3))
cat("\n=== (2) 协变量调整对治疗效应标准误的影响 ===\n")
for (fm in c("Rx", "Rx + logwbc")) { f <- coxph(as.formula(paste("Surv(t, d) ~", fm)), data = rem, ties = "breslow"); cat(sprintf("remission %-14s b=%.3f se=%.4f\n", fm, coef(f)[1], sqrt(vcov(f)[1,1]))) }
vet <- veteran; vet$trt <- as.integer(vet$trt == 2); vet$celltype <- relevel(vet$celltype, "squamous")
for (fm in c("trt", "trt + karno + celltype")) { f <- coxph(as.formula(paste("Surv(time, status) ~", fm)), data = vet, ties = "breslow"); cat(sprintf("vets %-24s b=%.3f se=%.4f\n", fm, coef(f)[1], sqrt(vcov(f)[1,1]))) }
cat("\n=== (3) 风险比的不可压缩性：随机化试验的模拟（无混杂）===\n")
set.seed(2026); n <- 200000
trt <- rbinom(n, 1, 0.5); z <- rbinom(n, 1, 0.5)     # z：与治疗独立的强预后因素
h <- 0.1*exp(log(2)*trt + log(5)*z); tt <- rexp(n, h); cens <- runif(n, 0, 10)
d <- as.integer(tt <= cens); time <- pmin(tt, cens)
f1 <- coxph(Surv(time, d) ~ trt); f2 <- coxph(Surv(time, d) ~ trt + z)
cat(sprintf("未调整 HR=%.3f；调整 z 后 HR=%.3f（真实条件 HR=2）\n", exp(coef(f1)), exp(coef(f2)[1])))
cat("\n=== (4) 分层 Cox 的 score 检验与分层 log-rank ===\n")
rem$lwbc3 <- cut(rem$logwbc, c(-Inf, 2.30, 3.00, Inf), labels = 1:3)
print(survdiff(Surv(t, d) ~ Rx + strata(lwbc3), data = rem)$chisq)
for (m in c("breslow", "efron", "exact")) { f <- coxph(Surv(t, d) ~ Rx + strata(lwbc3), data = rem, ties = m); cat(sprintf("%-8s score=%.3f  HR=%.2f\n", m, summary(f)$sctest[1], exp(coef(f)))) }
cat("\n=== (5) 样本量：Simpson 公式 ===\n")
psi <- log(0.60)/log(0.41); th <- log(psi); cat(sprintf("psi=%.3f theta=%.3f d=%.1f\n", psi, th, 4*(qnorm(0.975)+qnorm(0.9))^2/th^2))
for (al in c(0.10, 0.05, 0.01)) cat(al, round((qnorm(1-al/2) + qnorm(c(0.8, 0.9, 0.95)))^2, 2), "\n")
Pd <- function(S, a, f) 1 - (S(f) + 4*S(0.5*a + f) + S(a + f))/6
S0 <- function(t) exp(-0.10*t); S1 <- function(t) exp(-0.05*t); Sbar <- function(t) (S0(t) + S1(t))/2
cat(sprintf("Kleinbaum 例（A=2, F=4）：Simpson p=%.4f；精确=%.4f；MF 近似=%.4f\n", Pd(Sbar, 2, 4),
  1 - 0.5*(exp(-0.4)*(1-exp(-0.2))/0.2 + exp(-0.2)*(1-exp(-0.1))/0.1), 1 - Sbar(5)))
cat(sprintf("A=2, F=0：Simpson p=%.4f；精确=%.4f\n", Pd(Sbar, 2, 0), 1 - 0.5*((1-exp(-0.2))/0.2 + (1-exp(-0.1))/0.1)))
