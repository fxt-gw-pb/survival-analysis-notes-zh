# 第 8 章数值核对：复发事件的 CP、分层 CP、Gap Time、Marginal 四种方法（膀胱癌数据）
# 原书数据即 Byar 膀胱癌数据（R survival 包的 bladder1 去掉吡哆醇组），SAS PHREG 默认 Breslow 处理结。
suppressMessages(library(survival))
data(cancer, package = "survival")
# 原书的 CP 数据：每人最多计前 4 次复发；第 4 次复发后若仍有随访，再加一段删失区间（如第 26 号 12–30 月）。
# R 的 bladder2 缺少这段尾部区间，因此由 bladder1（含全部复发与末次随访）重建；去掉吡哆醇组后共 86 人，编号与原书相同。
b1 <- subset(bladder1, treatment != "pyridoxine"); ids <- sort(unique(b1$id))
b2 <- do.call(rbind, lapply(seq_along(ids), function(k) { s <- subset(b1, id == ids[k]); fu <- max(s$stop)
  et <- head(s$stop[s$status == 1], 4); st <- c(0, et); en <- c(et, fu); ev <- c(rep(1, length(et)), 0)
  keep <- rep(TRUE, length(st)); if (length(et) > 0 && fu == tail(et, 1)) keep[length(keep)] <- FALSE
  data.frame(id = k, int = seq_len(sum(keep)), event = ev[keep], start = st[keep], stop = en[keep],
             tx = as.integer(s$treatment[1] == "thiotepa"), num = s$number[1], size = s$size[1]) }))
write.csv(b2, "data/bladder_cp.csv", row.names = FALSE)   # 与原书表 8.4 的格式相同（第 1 号随访时间为 0）
b2 <- subset(b2, stop > start)                            # 去掉随访时间为 0 的第 1 号，剩 85 人
b2$gstop <- b2$stop - b2$start                            # Gap Time：每段从 0 重新计时
bm <- transform(bladder, tx = rx - 1, num = number, int = enum)  # Marginal：R 的 bladder 即 WLW 格式，每人 4 行
rob <- function(f, nm = "tx") { s <- summary(f)$coefficients
  c(beta = unname(coef(f)[nm]), se_nr = s[nm, "se(coef)"], se_r = s[nm, "robust se"],
    p_nr = 2 * pnorm(-abs(coef(f)[nm] / s[nm, "se(coef)"])), p_r = s[nm, "Pr(>|z|)"]) }

cat("== CP（表 8.8）\n")
cp <- coxph(Surv(start, stop, event) ~ tx + num + size, data = b2, ties = "breslow", cluster = id)
s <- summary(cp)$coefficients; print(round(s, 4)); cat("-2 log L =", round(-2 * cp$loglik[2], 3), "\n")
cat("== 稳健协方差矩阵（表 8.9）\n"); print(round(vcov(cp), 5))
cp0 <- coxph(Surv(start, stop, event) ~ tx + num + size, data = b2, ties = "breslow")
cpi <- coxph(Surv(start, stop, event) ~ tx * num + tx * size, data = b2, ties = "breslow")
cat("交互作用组块检验 LR =", round(2 * (cpi$loglik[2] - cp0$loglik[2]), 3), " P =",
    round(pchisq(2 * (cpi$loglik[2] - cp0$loglik[2]), 2, lower.tail = FALSE), 3), "\n")
print(round(cox.zph(cp0)$table, 3))
r <- rob(cp); ci <- exp(r["beta"] + c(-1, 1) * 1.96 * r["se_r"])
cat("robust Wald chi2 =", round((r["beta"] / r["se_r"])^2, 4), " P =", round(r["p_r"], 4), " HR =", round(exp(r["beta"]), 3),
    " 95% CI =", round(ci, 3), "\n\n")

cat("== 无交互作用模型的 tx（表 8.10、8.11、8.13）\n")
b4 <- subset(b2, int <= 4)   # 第 5 段（第 4 次复发后的尾部随访）没有事件，对分层模型没有贡献
scp <- coxph(Surv(start, stop, event) ~ tx + num + size + strata(int), data = b4, ties = "breslow", cluster = id)
gt  <- coxph(Surv(gstop, event) ~ tx + num + size + strata(int), data = b4, ties = "breslow", cluster = id)
mg  <- coxph(Surv(stop, event) ~ tx + num + size + strata(int), data = bm, ties = "breslow", cluster = id)
tab <- rbind(CP = rob(cp), SCP = rob(scp), GT = rob(gt), M = rob(mg))
print(round(cbind(tab, HR = exp(tab[, "beta"]), invHR = 1 / exp(tab[, "beta"])), 4))
for (f in list(scp)) { r <- rob(f); cat("SCP robust chi2 =", round((r["beta"] / r["se_r"])^2, 4), " CI =",
  round(exp(r["beta"] + c(-1, 1) * 1.96 * r["se_r"]), 3), "\n") }

cat("\n== 交互作用 SC 模型：各层 tx 系数（稳健 SE）（表 8.12）\n")
inter <- function(fm, data) { f <- coxph(fm, data = data, ties = "breslow", cluster = id)
  s <- summary(f)$coefficients; k <- grep("^tx", rownames(s)); round(rbind(beta = s[k, "coef"], se_r = s[k, "robust se"]), 3) }
print(inter(Surv(start, stop, event) ~ tx:strata(int) + num:strata(int) + size:strata(int) + strata(int), b4))
print(inter(Surv(gstop, event) ~ tx:strata(int) + num:strata(int) + size:strata(int) + strata(int), b4))
print(inter(Surv(stop, event) ~ tx:strata(int) + num:strata(int) + size:strata(int) + strata(int), bm))
lrt <- function(fm0, fm1, data) { f0 <- coxph(fm0, data = data, ties = "breslow"); f1 <- coxph(fm1, data = data, ties = "breslow")
  x <- 2 * (f1$loglik[2] - f0$loglik[2]); c(LR = round(x, 3), df = length(coef(f1)) - length(coef(f0)), P = round(pchisq(x, length(coef(f1)) - length(coef(f0)), lower.tail = FALSE), 3)) }
cat("SCP 交互 vs 无交互 LR："); print(lrt(Surv(start, stop, event) ~ tx + num + size + strata(int),
  Surv(start, stop, event) ~ tx:strata(int) + num:strata(int) + size:strata(int) + strata(int), b4))

cat("\n== 数据概况\n")
ev <- tapply(b2$event, b2$id, sum); print(table(ev))
cat("有 4 次事件的比例（四舍五入前）:", round(mean(ev == 4), 3), "  有 >= 1 次事件:", sum(ev >= 1), "\n")

cat("\n== 测验 2：除颤器数据（原书测验中印出的 36 人 CP 格式数据；含缺失值的 2 行不参与分析）\n")
df <- subset(read.csv("data/defib_cp.csv"), !is.na(event))
df$int <- ave(df$id, df$id, FUN = seq_along); df$gstop <- df$stop - df$start
fit4 <- list(
  CP  = coxph(Surv(start, stop, event) ~ tx + smoking, data = df, ties = "breslow", cluster = id),
  SCP = coxph(Surv(start, stop, event) ~ tx + smoking + strata(int), data = df, ties = "breslow", cluster = id),
  GT  = coxph(Surv(gstop, event) ~ tx + smoking + strata(int), data = df, ties = "breslow", cluster = id))
# Marginal：每人 3 行（最多 3 次事件），第 k 行的时间 = 第 k 次事件的时间，未发生则取末次随访时间并记为删失
last <- tapply(df$stop, df$id, max)
mk <- do.call(rbind, lapply(split(df, df$id), function(s) { et <- s$stop[s$event == 1]
  data.frame(id = s$id[1], int = 1:3, stime = sapply(1:3, function(k) if (k <= length(et)) et[k] else max(s$stop)),
             event = as.integer(1:3 <= length(et)), tx = s$tx[1], smoking = s$smoking[1]) }))
fit4$M <- coxph(Surv(stime, event) ~ tx + smoking + strata(int), data = mk, ties = "breslow", cluster = id)
print(round(t(sapply(fit4, function(f) { r <- rob(f); c(r[c("beta", "se_r")], chi2 = unname((r["beta"] / r["se_r"])^2), P = unname(r["p_r"]),
  HR = exp(unname(r["beta"])), lo = exp(unname(r["beta"]) - 1.96 * unname(r["se_r"])), hi = exp(unname(r["beta"]) + 1.96 * unname(r["se_r"]))) })), 4))
cat("Marginal 交互作用 LR："); print(lrt(Surv(stime, event) ~ tx + smoking + strata(int),
  Surv(stime, event) ~ tx:strata(int) + smoking:strata(int) + strata(int), mk))
