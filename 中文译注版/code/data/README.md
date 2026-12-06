# remission.csv —— Freireich 等 (1963) 白血病缓解数据（Kleinbaum 书中的 anderson.dat）

| 列 | 含义 |
|---|---|
| id | 第 1 章表 1.5 的个体编号（1–21 治疗组，22–42 安慰剂组） |
| t | 缓解时间（周） |
| d | 1 = 脱离缓解（失效），0 = 删失 |
| rx | 第 1 章的组别 X：1 = 治疗组，0 = 安慰剂组 |
| Rx | 第 3 章及 anderson.dat 的编码：1 = 安慰剂（标准治疗），0 = 新治疗 |
| sex | anderson.dat 中的 Sex 列（原样照录） |
| logwbc | log 白细胞计数 |

# bladder_cp.csv —— 第 8 章膀胱癌复发数据（Byar 1980），CP（开始，结束）格式，与原书表 8.4 相同

由 `code/ch8_check.R` 从 R `survival::bladder1`（去掉吡哆醇组，86 人）重建：每人最多计前 4 次复发，第 4 次复发后若仍有随访，再加一段删失区间。

| 列 | 含义 |
|---|---|
| id | 原书编号 1–86（1 号随访时间为 0，分析时去掉，剩 85 人） |
| int | 区间号（＝分层方法的层号；第 5 段为第 4 次复发后的尾部随访，无事件） |
| event | 1 = 该区间以复发结束，0 = 删失 |
| start, stop | 区间的开始、结束时间（月） |
| tx | 1 = 噻替派，0 = 安慰剂 |
| num, size | 肿瘤的初始数目、初始最大直径（cm） |

# defib_cp.csv —— 第 8 章测验第 2 题的除颤器数据（36 人），按测验中印出的数据录入

列：id, event, start, stop, tx（1 = 治疗 A，0 = 治疗 B）, smoking（1 = 曾经吸烟）。5 号与 16 号各有一行缺失值（原书印作“.”），分析时去掉。

# byar.csv —— 第 9 章 Byar 前列腺癌试验数据（Byar & Green 1980），按原书分组

由 `code/ch9_check.R` 从 Vanderbilt 公开数据库的 prostate.rda（502 人）整理；分组与死因归类见该脚本开头的注释。

| 列 | 含义 |
|---|---|
| id | 原始患者编号（patno） |
| time | 自随机化起的随访时间（月） |
| cause | 0 = 删失（存活），1 = 癌症死亡（前列腺癌 + 其他癌症），2 = CVD 死亡（心脏或血管、脑血管、肺栓塞），3 = 其他死亡 |
| Rx, Age, Wt, PF, Hx, HG, SZ, SG | 原书表中的分组变量；有缺失者分析时剔除（剩 483 人） |

# bladder_cr.csv —— 第 9 章测验的 53 人膀胱癌竞争风险数据（假想），按测验中印出的数据录入

列：id, event（0 删失，1 局部复发，2 膀胱转移，3 其他转移）, time（月）, tx（1 = 治疗 A）, num, size。

# dialysis.csv —— 第 4 章延伸（取材自 Collett 第 4 章）的透析导管感染数据（13 人）

McGilchrist 与 Aisbett (1991) 的肾病患者数据中第 3 类疾病的 13 人，按 Collett 书中的表录入（同一批患者也在 R `survival::kidney` 中，disease = "Other"）。

| 列 | 含义 |
|---|---|
| patient | 编号 1–13 |
| time | 插管至因感染拔管的天数 |
| status | 1 = 因感染拔管，0 = 因其他原因拔管（删失） |
| age | 年龄（岁） |
| sex | 1 = 男，2 = 女 |

# cirrhosis_base.csv / cirrhosis_visits.csv —— 第 6 章延伸（取材自 Collett 第 8 章）的假想肝硬化研究（12 人）

按 Collett 书中两张表录入（数据为人为构造，用来演示时依协变量）。

- `cirrhosis_base.csv`：id, time（天）, status（1 = 死亡）, treat（1 = Liverol，0 = 安慰剂）, age, lbr（入组时的 log 胆红素）
- `cirrhosis_visits.csv`：id, vtime（复诊时间，天）, lbr（该次复诊测得的 log 胆红素；新值从复诊时刻之后开始生效）

# breast_retraction.csv —— 第 7 章延伸（取材自 Collett 第 9 章）的乳房回缩区间删失数据（94 人）

Finkelstein 与 Wolfe (1985) 的数据，按 Collett 书中的表录入。每人只知道中度及以上乳房回缩发生在区间 (left, right] 内（月）。

| 列 | 含义 |
|---|---|
| id | 1–46 单纯放疗，47–94 放疗加辅助化疗 |
| left | 区间左端（最后一次未见回缩的复诊时间；0 表示首次复诊时已回缩，即左删失） |
| right | 区间右端（首次发现回缩的复诊时间；空白表示到最后一次复诊仍未回缩，即右删失） |
| treat | 0 = 单纯放疗，1 = 放疗加化疗 |

# ulcer.csv —— 第 7 章延伸（取材自 Collett 第 9 章）的溃疡复发数据（比利时的 43 名患者）

Whitehead (1989) 多国试验中比利时的数据，按 Collett 书中的表录入。第 6、12 个月做内镜检查；有症状者可在两次检查之间就诊。

| 列 | 含义 |
|---|---|
| id | 编号 |
| age | 年龄 |
| dur | 病程：1 = 不足 5 年，2 = 5 年及以上 |
| treat | 治疗 A 或 B |
| time | 最后一次就诊的时间（月） |
| result | 内镜结果：1 = 未见溃疡，2 = 发现溃疡复发 |
