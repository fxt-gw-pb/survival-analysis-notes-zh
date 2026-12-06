# 第 9 章数值核对：竞争风险（Byar 前列腺癌数据）
# 数据来源：Vanderbilt 生物统计系公开数据库 prostate.rda（Byar & Green 1980，502 名患者；Hmisc::getHdata(prostate) 同一份）。
# 原书的分组与死因归类（逐位复现表 9.1–9.3 后确定）：
#   Rx：0 = 安慰剂或 0.2 mg DES，1 = 1.0 或 5.0 mg DES；Age：0 ≤74，1 75–79，2 ≥80；Wt（标准化体重）：0 ≥100，1 80–99，2 <80；
#   PF：0 = 正常活动，1 = 活动受限；Hx：心血管病史；HG：0 ≥12，1 9.0–11.9，2 <9 g/100 ml；SZ：0 <30 cm²，1 ≥30；SG：0 ≤10，1 >10。
#   死因：Cancer = 前列腺癌 + 其他癌症；CVD = 心脏或血管 + 脑血管 + 肺栓塞；Other = 其余死因；alive = 删失。
#   协变量有缺失的 19 人被剔除，分析样本 483 人。SAS/Stata 默认 Breslow 处理结。
suppressMessages(library(survival))
if (!file.exists("data/byar.csv")) {
  e <- new.env(); load(Sys.getenv("PROSTATE_RDA"), envir = e)
  p <- as.data.frame(lapply(e$prostate, function(v) if (is.factor(v)) as.character(v) else as.vector(v)))
  cvd <- c("dead - heart or vascular", "dead - cerebrovascular", "dead - pulmonary embolus")
  byar <- with(p, data.frame(id = patno, time = dtime,
    cause = ifelse(status == "alive", 0, ifelse(status %in% c("dead - prostatic ca", "dead - other ca"), 1, ifelse(status %in% cvd, 2, 3))),
    Rx = as.integer(rx %in% c("1.0 mg estrogen", "5.0 mg estrogen")),
    Age = ifelse(age <= 74, 0, ifelse(age <= 79, 1, 2)), Wt = ifelse(wt >= 100, 0, ifelse(wt >= 80, 1, 2)),
    PF = as.integer(pf != "normal activity"), Hx = hx, HG = ifelse(hg >= 12, 0, ifelse(hg >= 9, 1, 2)),
    SZ = as.integer(sz >= 30), SG = as.integer(sg > 10)))
  write.csv(byar, "data/byar.csv", row.names = FALSE)
}
d <- na.omit(read.csv("data/byar.csv"))
cat("分析样本", nrow(d), "人；死因分布：\n"); print(table(c("删失", "Cancer", "CVD", "Other")[d$cause + 1]))
X <- c("Rx", "Age", "Wt", "PF", "Hx", "HG", "SZ", "SG")
fmX <- paste(X, collapse = " + ")
tab <- function(f) { s <- summary(f)$coefficients; round(cbind(Coef = s[, 1], SE = s[, 3], P = s[, 5], HR = s[, 2]), 3) }
cs <- function(k, data = d) { data$ev <- as.integer(data$cause == k); coxph(as.formula(paste("Surv(time, ev) ~", fmX)), data = data, ties = "breslow") }

cat("\n== 方法 1：各死因单独建模（表 9.1–9.3）\n")
fits <- lapply(1:3, cs)
for (k in 1:3) { cat(c("Cancer", "CVD", "Other")[k], " log L =", round(fits[[k]]$loglik[2], 3), "\n"); print(tab(fits[[k]])) }
b <- coef(fits[[1]])["Rx"]; s <- sqrt(vcov(fits[[1]])["Rx", "Rx"])
cat("Cancer：Wald =", round((b / s)^2, 3), " 95% CI =", round(exp(b + c(-1, 1) * 1.96 * s), 3), "\n")

cat("\n== 敏感性分析（表 9.4、9.5）\n")
w1 <- d; w1$cause[w1$cause %in% 2:3] <- 1
w2 <- d; w2$time[w2$cause %in% 2:3] <- max(d$time); w2$cause[w2$cause %in% 2:3] <- 0
cat("最长生存时间 =", max(d$time), "个月\n")
f1 <- cs(1, w1); f2 <- cs(1, w2)
cat("最坏情形 (1) log L =", round(f1$loglik[2], 3), "\n"); print(tab(f1))
cat("最坏情形 (2) log L =", round(f2$loglik[2], 3), "\n"); print(tab(f2))

cat("\n== Fine–Gray 部分分布风险模型（表 9.10）\n")
fg <- finegray(Surv(time, factor(cause, 0:3)) ~ ., data = d, etype = "1")
ffg <- coxph(as.formula(paste("Surv(fgstart, fgstop, fgstatus) ~", fmX)), data = fg, weights = fgwt, ties = "breslow")
s <- summary(ffg)$coefficients
print(round(cbind(Coef = s[, "coef"], SE = s[, "se(coef)"], robustSE = s[, "robust se"], P = s[, "Pr(>|z|)"], P_onesided = s[, "Pr(>|z|)"] / 2, HR = s[, "exp(coef)"]), 3)); cat("-2 log L =", round(-2 * ffg$loglik[2], 3), "\n")

cat("\n== 累积发生率（Aalen–Johansen，即 CIC）与按 Rx 分组的结果\n")
aj <- survfit(Surv(time, factor(cause, 0:3)) ~ Rx, data = d)
print(summary(aj, times = c(12, 24, 36, 48, 60, 72))$pstate[, 2:4] |> round(3))

cat("\n== Lunn–McNeil 增广数据（每人 3 行）\n")
aug <- do.call(rbind, lapply(1:3, function(k) transform(d, type = k, status = as.integer(cause == k))))
aug$D1 <- as.integer(aug$type == 1); aug$D2 <- as.integer(aug$type == 2); aug$D3 <- as.integer(aug$type == 3)
lm_int <- coxph(as.formula(paste("Surv(time, status) ~", fmX, "+", paste0("D2:", X, collapse = " + "), "+",
                                 paste0("D3:", X, collapse = " + "), "+ strata(type)")), data = aug, ties = "breslow")
cat("LM（交互作用 SC，表 9.14） log L =", round(lm_int$loglik[2], 3), "\n"); print(tab(lm_int))
V <- vcov(lm_int); for (g in 2:3) { nm <- paste0("Rx:D", g); if (!nm %in% names(coef(lm_int))) nm <- paste0("D", g, ":Rx")
  est <- coef(lm_int)["Rx"] + coef(lm_int)[nm]; se <- sqrt(V["Rx", "Rx"] + V[nm, nm] + 2 * V["Rx", nm])
  cat("g =", g, " b1+d =", round(est, 3), " SE =", round(se, 3), " HR =", round(exp(est), 3), "\n") }
lm_alt <- coxph(as.formula(paste("Surv(time, status) ~", paste0("D1:", X, collapse = " + "), "+", paste0("D2:", X, collapse = " + "), "+",
                                 paste0("D3:", X, collapse = " + "), "+ strata(type)")), data = aug, ties = "breslow")
cat("LMalt（表 9.15） log L =", round(lm_alt$loglik[2], 3), "\n"); print(tab(lm_alt))
lm_no <- coxph(as.formula(paste("Surv(time, status) ~", fmX, "+ strata(type)")), data = aug, ties = "breslow")
cat("无交互作用 SC LM（表 9.16） log L =", round(lm_no$loglik[2], 3), "\n"); print(tab(lm_no))
LR <- 2 * (lm_int$loglik[2] - lm_no$loglik[2]); cat("LR =", round(LR, 2), " df = 16  P =", signif(pchisq(LR, 16, lower.tail = FALSE), 3), "\n")
all <- d; all$ev <- as.integer(all$cause > 0)
fall <- coxph(as.formula(paste("Surv(time, ev) ~", fmX)), data = all, ties = "breslow")
cat("（对照）全死因 Cox 模型 log L =", round(fall$loglik[2], 3), " Rx =", round(coef(fall)["Rx"], 3), "\n")
lmu <- coxph(as.formula(paste("Surv(time, status) ~ D2 + D3 +", fmX, "+", paste0("D2:", X, collapse = " + "), "+",
                              paste0("D3:", X, collapse = " + "))), data = aug, ties = "breslow")
cat("LMU（不分层）：D2、D3 系数 =", round(coef(lmu)[c("D2", "D3")], 3), "\n"); print(round(cox.zph(lmu)$table[c("D2", "D3", "GLOBAL"), ], 3))

cat("\n== 测验：53 人膀胱癌竞争风险数据（测验中印出的数据；测验输出用 Efron 法处理结，与 R 默认一致）\n")
bc <- read.csv("data/bladder_cr.csv")
for (k in 1:3) { bc$ev <- as.integer(bc$event == k); f <- coxph(Surv(time, ev) ~ tx + num + size, data = bc, ties = "efron")
  cat("event =", k, "\n"); print(tab(f)) }
baug <- do.call(rbind, lapply(1:3, function(k) transform(bc, type = k, status = as.integer(event == k), d1 = as.integer(k == 1), d2 = as.integer(k == 2), d3 = as.integer(k == 3))))
flm <- coxph(Surv(time, status) ~ tx + num + size + d2:tx + d2:num + d2:size + d3:tx + d3:num + d3:size + strata(type), data = baug, ties = "efron")
cat("LM：\n"); print(tab(flm))
fno <- coxph(Surv(time, status) ~ tx + num + size + strata(type), data = baug, ties = "efron")
cat("无交互作用 vs 交互作用 SC LM：LR =", round(2 * (flm$loglik[2] - fno$loglik[2]), 3), " df = 6\n")
