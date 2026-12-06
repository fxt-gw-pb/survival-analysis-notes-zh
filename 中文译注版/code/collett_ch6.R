# 第 6 章延伸（取材自 Collett 第 8 章）：假想肝硬化研究中的时依协变量（LOCF）、中介变量与条件生存概率
# 运行：Rscript code/collett_ch6.R
suppressMessages(library(survival))
b <- read.csv("code/data/cirrhosis_base.csv"); v <- read.csv("code/data/cirrhosis_visits.csv")
m2 <- function(f) -2*f$loglik[length(f$loglik)]
cat("=== 只用入组时的 log 胆红素 ===\n")
f0 <- coxph(Surv(time, status) ~ 1, data = b); cat("null:", -2*f0$loglik, "\n")
for (fm in c("age", "lbr", "age + lbr", "age + lbr + treat")) { f <- coxph(as.formula(paste("Surv(time, status) ~", fm)), data = b, ties = "breslow"); cat(sprintf("%-20s %.3f\n", fm, m2(f))) }
f <- coxph(Surv(time, status) ~ age + lbr + treat, data = b, ties = "breslow"); print(round(coef(f), 3)); cat("HR treat:", exp(coef(f)["treat"]), "\n")
cat("\n=== 时依的 log 胆红素（末次观察值结转）===\n")
d <- tmerge(b[, c("id", "time", "status", "treat", "age", "lbr")], b, id = id, death = event(time, status))
d <- tmerge(d, v, id = id, lbrt = tdc(vtime, lbr))
d$lbrt[is.na(d$lbrt)] <- d$lbr[is.na(d$lbrt)]
print(head(d[d$id %in% c(1, 4), c("id", "tstart", "tstop", "death", "lbrt")], 10))
for (fm in c("age", "lbrt", "age + lbrt", "lbrt + treat")) { f <- coxph(as.formula(paste("Surv(tstart, tstop, death) ~", fm)), data = d, ties = "breslow"); cat(sprintf("%-20s %.3f\n", fm, m2(f))) }
g <- coxph(Surv(tstart, tstop, death) ~ lbrt + treat, data = d, ties = "breslow"); print(round(summary(g)$coefficients[, c(1, 2, 3)], 3))
cat("\n=== 基线累积风险与条件生存概率 P(t, t+360) ===\n")
H <- basehaz(g, centered = FALSE); H <- H[!duplicated(H$hazard) | H$hazard == 0, ]; print(H)
H0 <- stepfun(H$time, c(0, H$hazard))
lbr_at <- function(i, t) { vv <- v[v$id == i & v$vtime < t, ]; if (nrow(vv) == 0) b$lbr[b$id == i] else vv$lbr[which.max(vv$vtime)] }
for (i in c(1, 7)) { cat("patient", i, ":")
  for (t in c(0, 360, 720, 1080, 1440)) { eta <- coef(g)["lbrt"]*lbr_at(i, t + 1e-9) + coef(g)["treat"]*b$treat[b$id == i]
    cat(sprintf(" %.3f", exp(-(H0(t + 360) - H0(t))*exp(eta)))) }
  cat("\n") }
cat("\n=== 各 360 天区间的期望死亡数（对区间起点仍存活者求和）与观察死亡数 ===\n")
starts <- c(0, 360, 720, 1080, 1440)
expd <- sapply(starts, function(t) sum(sapply(b$id[b$time > t], function(i) {
  eta <- coef(g)["lbrt"]*lbr_at(i, t + 1e-9) + coef(g)["treat"]*b$treat[b$id == i]
  1 - exp(-(H0(t + 360) - H0(t))*exp(eta)) })))
obsd <- sapply(starts, function(t) sum(b$status == 1 & b$time > t & b$time <= t + 360))
print(round(rbind(expected = expd, observed = obsd), 2))
