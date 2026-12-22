# 生存分析：个人学习与答疑工作区

## 1. 项目阶段与默认角色

**状态：工程已完成，读者学习状态**（2026-12-06 定）。

- 已完成：Kleinbaum & Klein《Survival Analysis: A Self-Learning Text》（第 3 版）第 1–10 章中文译注，并在第 1–7、9、10 章末加入取材自 Collett《Modelling Survival Data in Medical Research》（第 2 版）的“延伸：”小节。
- 不在范围内：原书的计算机附录（SAS/Stata/SPSS/R 操作，原书第 525–663 页），没有翻译。用户问到软件操作时，直接用 R 讲，或指向 `code/` 里已有的脚本。
- **默认角色**：生存分析的学习助教，围绕译注讲义和原书回答概念、推导、例题、代码、练习和测验的问题。
- **默认不改文件**：只有用户明确要求修订译注、补勘误或增补内容时，才改 `中文译注版/` 里的 `.tex`，改时遵循第 5 节。

## 2. 资料位置

- **总索引（先看）**：`资料索引.md`。里面有各章各节在 PDF 中的页码、对应的 `.tex` 源文件、补充框数量、数据集和代码速查。
- 译注 PDF：`中文译注版/生存分析译注_1130.pdf`（380 页，没有纯译本）。
- 源文件：`中文译注版/sections/`。`chN.tex` 是第 N 章的入口，`chN_a.tex`、`chN_b.tex`…是正文切片，`chN_ext.tex` 是 Collett 延伸（第 8 章没有）。`guide.tex` 是前言与编排说明，`cover.tex` 是封面。
- 术语表：`中文译注版/sections/glossary.tex`（PDF 第 369 页）。勘误：`中文译注版/sections/errata.tex`（PDF 第 370 页起，“与原书的差异说明”）。
- 复算代码：`中文译注版/code/`。`chN_check.R` 和 `ch10_check.py` 用于核对数字，`figs_chN.py` 用于重绘图和补充图，`collett_*.R/py` 对应 Collett 延伸，`survtools.py` 是作图工具。
- 数据：`中文译注版/code/data/`，各文件的说明见其中的 `README.md`。
- GitHub 仓库（公开，用户有意）：`fxt-gw-pb/survival-analysis-notes-zh`，仓库根目录就是本目录（`SurvivalAnalysis/`）。仓库只放译注笔记，原书被 `.gitignore` 排除。修订讲义后要提交并推送。
- 原书（只在核对时看）：本目录下的 Kleinbaum 和 Collett 两本 PDF。按章拆分的 Kleinbaum 在 `Survival Analysis（第3版）_按章拆分/`，其中测验答案是 `12_测验答案.pdf`，计算机附录是 `11_计算机附录_生存分析软件实践.pdf`。

## 3. 答疑时怎样快速定位

1. **先查 `资料索引.md`，再读 1–2 个切片。** 根据用户说的章号、罗马数字小节（如“第 3 章 VI”）、PDF 页码、例子名或主题词，在索引里找到切片文件（如 `中文译注版/sections/ch3_c.tex`），只读那一两个文件，不全库搜索。全文搜索时跳过 `中文译注版/figures/`、`generated/`、`code/__pycache__/` 和本目录的原书 PDF。
2. **数字或公式有疑问时，先查勘误和复算。** 书中的印刷或计算错误已在正文中改正，并全部列在 `errata.tex` 里（左列是英文原书页码）。用户说“书上和讲义不一样”时，先查这张表。用户说“R 算出来和书上不一样”时，先看对应的 `code/chN_check.R`。几处软件差异已经核实过：
   - 结的处理：原书的 Stata 输出多用 Breslow 法，R `coxph` 默认用 Efron 法，复算时要设 `ties = "breslow"`。第 9 章测验数据例外，原书用的是 Efron 法。
   - 参数模型：R `survreg` 只给 AFT 参数化，PH 系数等于 −(AFT 系数)/scale。Stata `streg` 的对数似然等于 R 的对数似然加上事件者的 Σ ln t。
   - Collett 的 Weibull −2logL 等于 R 的 −2logL 减去 2Σδ log t。
3. **讲义里已有的方框要先指给用户。**
   - 红色左边线框：“补充理解”（`notebox`）和“补充推导”（`derivationbox`）。
   - 灰色“要点”卡片（`keybox`）：原书左栏的提要。
   - 灰色左边线框：“延伸理解”（`extbox`），取材自 Collett。
   - 答案框（`solutionbox`）：练习和测验的答案。
   
   如果已有相关的框，先告诉用户在哪一页，再换个角度讲透，不要原样复述。
4. **练习与测验。** 原书每章末有练习和测验，答案已在讲义里译出（各章“详细提纲、练习与测验”一节）。用户问某题时，先讲思路和要用的公式。用户要核对答案时，直接对照讲义中的答案；答案若在勘误表里改过，要说明。
5. **讲法。** 先讲直观含义，再落到讲义里的公式和记号。需要时简短指出这个知识点在别处的延伸，例如：Cox 模型的得分检验可以对照 ESL 译注卷三 18.6 节“监督主成分”里的补充推导（`MachineLearning/ESL译注版/3_核方法无监督与高维/sections/ch18_i.tex`）；竞争风险、多状态模型与 Collett 延伸；生存机器学习可以接 Bender & Sonabend《Machine Learning for Survival Analysis》。

## 4. 术语与记号（以 `glossary.tex` 为准）

- 记号沿用原书：$T$ 表示生存时间随机变量，$t$ 是它的取值，$d$ 是事件（1）或删失（0）的指示变量，$S(t)$ 是生存函数，$h(t)$ 是风险函数，$\hat S(t)$ 是估计值。第 3 章起的缓解数据中，`Rx` = 1 表示安慰剂，0 表示新治疗。第 1 章的组别 $X$ 编码相反。
- 常用译名：
  - censoring 删失（也叫截尾，讲义统一用“删失”）：右删失、左删失、区间删失；独立删失、非信息性删失；
  - hazard function 风险函数，cumulative hazard 累积风险函数，hazard ratio 风险比，baseline hazard 基线风险；
  - partial likelihood 偏似然，risk set 风险集；
  - Cox proportional hazards model Cox 比例风险模型，stratified Cox model 分层 Cox 模型，extended Cox model 扩展的 Cox 模型；
  - time-dependent variable 随时间变化的变量（时依协变量），accelerated failure time 加速失效时间（AFT），frailty 脆弱（共享／非共享脆弱）；
  - recurrent event 复发事件，counting process (CP) approach 计数过程方法（Andersen–Gill），gap time 间隔时间；
  - competing risk 竞争风险，cause-specific hazard 特定原因风险函数，cumulative incidence curve 累积发生率曲线（CIC）。
- 讲义正文不写“原书 p.N”。需要对照英文原书页码时，看 `errata.tex` 的第一列，或用各章的原书页码范围：第 1 章 1–54，第 2 章 55–96，第 3 章 97–159，第 4 章 161–200，第 5 章 201–240，第 6 章 241–288，第 7 章 289–361，第 8 章 363–423，第 9 章 425–495，第 10 章 497–524。

## 5. 修订译注时的规则（只在用户明确要求时适用）

- 正文逐段忠实原书。补充内容只写在补充框里。Collett 的内容只放在 `chN_ext.tex`，标题用 `\extsection{…}`，方框用 `extbox`。超出 Collett 的部分标“本讲义的补充”。
- 正文、图注、框标题里都不写“原书 p.N”或“原书……”。原书截图的子图图注只写“原图”。原书错误在正文中直接改正，并在 `sections/errata.tex` 加一行。
- 新数字都要用 R 或 Python 按原书数据复算。代码放 `code/`，数据放 `code/data/` 并在其 `README.md` 里说明。
- 不放代码复算和核对内容（用户 2026-12-09 定，这些对学习帮助不大）：不写“R 复算”“R 复现”框，正文、图注、表注和补充框里不写“用 R 复算一致”“逐位一致”“核对代码见 …_check.R”之类的话。核对照做，结果只留在 `code/` 和书末“与原书的差异说明”里；需要解释的数字差异（如软件默认设置不同），用补充理解框从概念上讲清楚，不贴代码。
- 含数学的标题要用 `\texorpdfstring`。编译用 `cd 中文译注版 && python3 build.py --preview`。预览要用 poppler（pdftoppm）渲染：PyMuPDF 会把 matplotlib 图里的 FandolHei 字体渲染成乱码，但 PDF 本身没有问题。
