"""第 10 章补充图。运行：python3 code/figs_ch10.py

公式与 code/ch10_check.py 相同：Freedman 事件数公式 (1)–(3)，功效公式 (2)，公式 2 的 pEV（均匀入组、指数生存）。
"""
import sys
from math import log
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import norm

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
sys.path.insert(0, str(ROOT / 'code'))
import sci_palette as sp  # noqa: E402
import ch10_check as c10  # noqa: E402

sp.apply(font_size=8)
FIG = ROOT / 'figures'


def power_nev():
    """(a) 给定效应量 D 时功效随事件数的变化；(b) 所需事件数随 D 的变化（80%/90% 功效，R = 1 与 R = 2）。"""
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(6.6, 2.6))
    nev = np.linspace(1, 300, 600)
    cols = sp.ordinal(3, light=0.75, dark=0.15)
    for D, c in zip([1.5, 2, 3], cols):
        zev = np.sqrt(nev) * (D - 1) / (D + 1) - 1.96
        a1.plot(nev, norm.cdf(zev), color=c, lw=1.5, label=f'D = {D}')
    for n, lab in [(71, '71 个事件：80%'), (100, '100 个事件：92%')]:
        p = norm.cdf(np.sqrt(n) / 3 - 1.96)
        a1.scatter([n], [p], color=sp.VERMILLION, s=18, zorder=3)
        a1.annotate(lab, (n, p), xytext=(n + 25, p - 0.17), fontsize=6.6, color=sp.INK2,
                    arrowprops=dict(arrowstyle='-', color=sp.CONTEXT, lw=0.6))
    a1.axhline(0.8, color=sp.CONTEXT, lw=0.7, ls=':')
    a1.axhline(0.9, color=sp.CONTEXT, lw=0.7, ls=':')
    a1.set_xlim(0, 300)
    a1.set_ylim(0, 1.02)
    a1.set_xlabel('事件数 $N_{EV}$')
    a1.set_ylabel('功效（$\\alpha=0.05$，双侧）')
    a1.set_title('(a) 功效与事件数：公式 (2)', loc='left')
    a1.legend(fontsize=6.8, loc='lower right')
    D = np.linspace(1.3, 3.0, 200)
    styles = [(0.20, 1, sp.BLUE, '-', '80%，R = 1'), (0.10, 1, sp.BLUE, '--', '90%，R = 1'),
              (0.20, 2, sp.VERMILLION, '-', '80%，R = 2'), (0.10, 2, sp.VERMILLION, '--', '90%，R = 2')]
    for beta, R, c, ls, lab in styles:
        a2.plot(D, [c10.nev(.05, beta, d, R) for d in D], color=c, ls=ls, lw=1.4, label=lab)
    a2.set_yscale('log')
    a2.set_yticks([30, 100, 300, 1000])
    a2.set_yticklabels(['30', '100', '300', '1000'])
    a2.set_xlabel('效应量 $D$（风险比的倒数等）')
    a2.set_ylabel('所需事件数 $N_{EV}$（对数刻度）')
    a2.set_title('(b) 所需事件数：公式 (1)、(3)', loc='left')
    a2.legend(fontsize=6.6, loc='upper right')
    fig.subplots_adjust(wspace=0.32)
    sp.save(fig, FIG / 'c10_power_nev')


def accrual_followup():
    """结直肠癌例子（NEV = 161，R = 1）：总样本量随随访期 F 的变化，三条线对应三种入组期 A。"""
    l0, l1 = log(2) / 6, log(2) / 10
    F = np.linspace(6, 24, 200)
    fig, ax = plt.subplots(figsize=(4.6, 2.6))
    cols = sp.ordinal(3, light=0.75, dark=0.15)
    table = {12: [(12, 206), (15, 194), (18, 186)], 15: [(12, 200), (18, 184)], 18: [(12, 196), (15, 188), (18, 182)]}
    for A, c in zip([12, 15, 18], cols):
        ax.plot(F, [c10.total_n(161, l1, l0, A, f, 1, 2)[0] for f in F], color=c, lw=1.5, label=f'入组期 A = {A} 个月')
        fx, ny = zip(*table[A])
        ax.scatter(fx, ny, color=c, s=16, zorder=3, edgecolor='white', lw=0.5)
    ax.set_xlabel('随访期 F（月）')
    ax.set_ylabel('所需总样本量 N')
    ax.set_xlim(6, 24)
    ax.legend(fontsize=6.8, loc='upper right')
    sp.save(fig, FIG / 'c10_accrual_followup')


if __name__ == '__main__':
    power_nev()
    accrual_followup()
