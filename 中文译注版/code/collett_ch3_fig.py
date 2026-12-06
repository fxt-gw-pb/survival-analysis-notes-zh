"""第 3 章延伸的补充图：karno 分组系数与线性项的对照。数值来自 code/collett_ch3.R（Breslow 处理结）。
运行：python3 code/collett_ch3_fig.py"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
import sci_palette as sp  # noqa: E402

sp.apply(font_size=8)
x = np.array([31.84, 56.59, 70.40, 82.85])          # 各四分位组 karno 的均数
b = np.array([0.0, -0.8529, -1.1888, -1.4141])      # celltype + 分组因子模型中的系数（第 1 组为 0）
se = np.array([0.0, 0.2438, 0.2947, 0.2782])
slope = -0.0309                                      # celltype + karno 模型中 karno 的系数
fig, ax = plt.subplots(figsize=(4.2, 2.7))
xx = np.linspace(25, 90, 50)
ax.plot(xx, slope * (xx - x[0]), color=sp.CONTEXT, lw=1.2, ls='--', label='线性项（斜率 $-0.031$/分）')
ax.errorbar(x[1:], b[1:], yerr=1.96 * se[1:], fmt='o', color=sp.FOCAL, ms=4, capsize=3, lw=1.1, label='分组因子的系数 ±1.96 se')
ax.plot(x[0], 0, 'o', color=sp.FOCAL, ms=4)
for xi, bi, lab in zip(x, b, ['≤40', '41–60', '61–75', '>75']):
    ax.annotate(lab, (xi, bi), textcoords='offset points', xytext=(6, 4), fontsize=6.5, color=sp.INK2)
ax.set_xlabel('Karnofsky 评分（各组均数）')
ax.set_ylabel('相对于第 1 组的对数风险比')
ax.legend(fontsize=6.5, loc='lower left')
sp.save(fig, ROOT / 'figures' / 'x3_karno_groups')
