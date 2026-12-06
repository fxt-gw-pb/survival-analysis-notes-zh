# 第 9 章延伸（取材自 Collett 第 11.4 节“多状态模型”）：用 R 的 mgus2 数据演示疾病—死亡三状态模型
# 状态：MGUS（未进展） -> 浆细胞恶性肿瘤（PCM） -> 死亡；以及 MGUS -> 死亡。时间单位：月。运行：Rscript code/collett_ch9.R
suppressMessages(library(survival))
m <- mgus2; m$male <- as.integer(m$sex == "M"); m$age10 <- m$age/10
cat("n =", nrow(m), " PCM:", sum(m$pstat), " deaths:", sum(m$death), " deaths after PCM:", sum(m$death[m$pstat == 1]), "\n")
# 1. MGUS -> PCM：死亡或失访时删失
f1 <- coxph(Surv(ptime, pstat) ~ age10 + male, data = m)
# 2. MGUS -> 死亡（未进展）：在进展时删失
m$t2 <- ifelse(m$pstat == 1, m$ptime, m$futime); m$d2 <- as.integer(m$pstat == 0 & m$death == 1)
f2 <- coxph(Surv(t2, d2) ~ age10 + male, data = m)
# 3. PCM -> 死亡：只含已进展者，以入组为时间起点、进展时刻“延迟进入”风险集
p <- m[m$pstat == 1, ]; p$stop <- pmax(p$futime, p$ptime + 0.5)
f3 <- coxph(Surv(ptime, stop, death) ~ age10 + male, data = p)
# 3b. 时钟重置：以进展为新的时间起点
f3b <- coxph(Surv(stop - ptime, death) ~ age10 + male, data = p)
tab <- function(f, nm) { s <- summary(f)$coefficients; cat(sprintf("%-28s events=%4d  HR(每10岁)=%.2f (%.2f, %.2f)  HR(男)=%.2f (%.2f, %.2f)\n", nm, f$nevent,
  exp(s[1,1]), exp(s[1,1]-1.96*s[1,3]), exp(s[1,1]+1.96*s[1,3]), exp(s[2,1]), exp(s[2,1]-1.96*s[2,3]), exp(s[2,1]+1.96*s[2,3]))) }
tab(f1, "MGUS -> PCM"); tab(f2, "MGUS -> 死亡"); tab(f3, "PCM -> 死亡（入组时间尺度）"); tab(f3b, "PCM -> 死亡（时钟重置）")
# 4. 把 PCM 作为时依协变量的扩展 Cox 模型（假定进展前后的死亡风险成比例）
d <- tmerge(m[, c("id", "age10", "male")], m, id = id, death = event(futime, death), pcm = tdc(ptime))
d$pcm[is.na(d$pcm)] <- 0
d <- tmerge(m[, c("id", "age10", "male")], m, id = id, death = event(futime, death), pcm = tdc(ifelse(pstat == 1, ptime, NA)))
f4 <- coxph(Surv(tstart, tstop, death) ~ age10 + male + pcm, data = d); s <- summary(f4)$coefficients
cat(sprintf("时依协变量模型：PCM 的 HR=%.2f (%.2f, %.2f)\n", exp(s[3,1]), exp(s[3,1]-1.96*s[3,3]), exp(s[3,1]+1.96*s[3,3])))
# 粗死亡率（每 100 人年）
py1 <- sum(m$t2)/12; py2 <- sum(p$stop - p$ptime)/12
cat(sprintf("死亡率：未进展 %.1f/100 人年；进展后 %.1f/100 人年\n", 100*sum(m$d2)/py1, 100*sum(p$death)/py2))
