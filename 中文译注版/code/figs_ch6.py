"""第 6 章重绘与补充图。运行：python3 code/figs_ch6.py"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
import sci_palette as sp  # noqa: E402

sp.apply(font_size=8)
FIG = ROOT / 'figures'


def hr_shapes():
    """三种时依 HR 形式的示意：E×t、单个 Heaviside 函数、四个时间区间。"""
    fig, axes = plt.subplots(1, 3, figsize=(6.6, 2.1))
    t = np.linspace(0, 10, 200)
    axes[0].plot(t, np.exp(0.1 + 0.18 * t), color=sp.BLUE)
    axes[0].set_title(r'(a) $E\times t$：$\widehat{HR}=e^{\hat\beta+\hat\delta t}$（$\hat\delta>0$）', fontsize=7.5)
    axes[1].step([0, 4, 10], [2.5, 1.4, 1.4], where='post', color=sp.BLUE)
    axes[1].axvline(4, color=sp.CONTEXT, ls=':', lw=0.8)
    axes[1].text(4.1, 2.3, '$t_0$', fontsize=8)
    axes[1].text(0.6, 2.62, r'$e^{\hat\beta}$', fontsize=8)
    axes[1].text(6, 1.52, r'$e^{\hat\beta+\hat\delta}$', fontsize=8)
    axes[1].set_title('(b) 一个 Heaviside 函数：两段常数 HR', fontsize=7.5)
    axes[1].set_ylim(0, 3.2)
    axes[2].step([0, 0.5, 1.0, 1.5, 2.2], [1.6, 1.2, 2.0, 0.8, 0.8], where='post', color=sp.BLUE)
    for c in (0.5, 1.0, 1.5):
        axes[2].axvline(c, color=sp.CONTEXT, ls=':', lw=0.8)
    for k, x in enumerate([0.25, 0.75, 1.25, 1.85]):
        axes[2].text(x, 2.25, rf'$e^{{\hat\delta_{k + 1}}}$', ha='center', fontsize=7.5)
    axes[2].set_title('(c) 四个时间区间：四段常数 HR', fontsize=7.5)
    axes[2].set_ylim(0, 2.6)
    axes[2].set_xlabel('t（年）')
    for ax in axes[:2]:
        ax.set_xlabel('t')
    for ax in axes:
        ax.set_ylabel('HR(t)')
        ax.set_yticks([])
    fig.tight_layout()
    sp.save(fig, FIG / 'c6_hr_shapes')


def addicts_hr():
    """按书中 addicts 数据的估计值绘制：诊所效应 HR(t) 的两种扩展 Cox 模型。"""
    t = np.linspace(0, 900, 400)
    b1, d, vb, vd, cov = -0.0183, 0.003, 0.347 ** 2, 0.001 ** 2, -0.000259
    l = b1 + d * t
    se = np.sqrt(vb + t ** 2 * vd + 2 * t * cov)
    fig, ax = plt.subplots(figsize=(4.8, 2.6))
    ax.fill_between(t, np.exp(l - 1.96 * se), np.exp(l + 1.96 * se), color=sp.BLUE, alpha=0.08, lw=0)
    ax.plot(t, np.exp(l), color=sp.BLUE, lw=1.5, label=r'诊所 $\times\,t$：$\exp(-0.0183+0.003t)$')
    pts = [91.5, 274, 458.5, 639, 821.5]
    hr = np.array([1.292, 2.233, 3.862, 6.677, 11.544])          # 表中五个时间点（输出给出的值）
    lo = np.array([0.741, 1.470, 2.298, 3.102, 3.976])
    hi = np.array([2.250, 3.391, 6.491, 14.372, 33.513])
    ax.errorbar(pts, hr, yerr=[hr - lo, hi - hr], fmt='o', color=sp.BLUE, ms=3.5, lw=0.9, capsize=2)
    ax.step([0, 365, 900], [1.583, 6.223, 6.223], where='post', color=sp.VERMILLION, lw=1.6,
            label='两个 Heaviside 函数：1.583 / 6.223')
    ax.fill_between([0, 365], 0.960, 2.611, color=sp.VERMILLION, alpha=0.10, lw=0)
    ax.fill_between([365, 900], 2.921, 13.259, color=sp.VERMILLION, alpha=0.10, lw=0)
    ax.axhline(1, color=sp.INK2, lw=0.7, ls='--')
    ax.axvline(365, color=sp.CONTEXT, lw=0.7, ls=':')
    ax.text(370, 0.62, '365 天', fontsize=7, color=sp.INK2)
    ax.set_yscale('log')
    ax.set_yticks([0.5, 1, 2, 5, 10, 20, 40], ['0.5', '1', '2', '5', '10', '20', '40'])
    ax.set_ylim(0.4, 60)
    ax.set_xlabel('t（天）')
    ax.set_ylabel('诊所 1 vs 诊所 2 的 HR(t)')
    ax.legend(fontsize=6.8, loc='upper left')
    sp.save(fig, FIG / 'c6_addicts_hr')


def immortal_time():
    """补充：斯坦福心脏移植数据（R survival::jasa）中把移植当固定变量造成的偏倚。"""
    fig = plt.figure(figsize=(6.6, 2.3))
    ax = fig.add_axes([0.04, 0.2, 0.5, 0.68])
    rows = [('患者甲：未移植', 0, 0, 140, 1), ('患者乙：第 60 天移植', 1, 60, 300, 1)]
    for k, (nm, tx, w, end, ev) in enumerate(rows):
        y = 2 - k
        if tx:
            ax.plot([0, w], [y, y], color=sp.ORANGE, lw=4, solid_capstyle='butt')
            ax.plot([w, end], [y, y], color=sp.BLUE, lw=4, solid_capstyle='butt')
            ax.text(w / 2, y + 0.22, '等待期\nHT(t)=0', ha='center', fontsize=6.5, color=sp.ORANGE)
            ax.text((w + end) / 2, y + 0.22, '移植后 HT(t)=1', ha='center', fontsize=6.5, color=sp.BLUE)
        else:
            ax.plot([0, end], [y, y], color=sp.ORANGE, lw=4, solid_capstyle='butt')
            ax.text(end / 2, y + 0.22, 'HT(t)=0', ha='center', fontsize=6.5, color=sp.ORANGE)
        ax.plot(end, y, 'x', color=sp.INK, ms=7, mew=1.6)
        ax.text(-8, y, nm, ha='right', va='center', fontsize=7)
    ax.annotate('错误做法把这一段\n也算作“移植组”的生存时间\n（不死亡才能活到移植：不朽时间）', xy=(30, 1), xytext=(95, 0.25),
                fontsize=6.5, color=sp.VERMILLION, arrowprops=dict(arrowstyle='->', color=sp.VERMILLION, lw=0.7))
    ax.set_xlim(-130, 330)
    ax.set_ylim(-0.2, 2.7)
    ax.axis('off')
    ax.set_title('(a) 时依变量 HT(t) 的定义', fontsize=8)
    ax2 = fig.add_axes([0.66, 0.22, 0.32, 0.62])
    est = [('移植作为固定变量\n（错误）', -1.3183, 0.2440, sp.VERMILLION), ('HT(t) 作为时依变量', 0.1237, 0.3007, sp.BLUE)]
    for k, (nm, b, se, col) in enumerate(est):
        ax2.errorbar(np.exp(b), k, xerr=[[np.exp(b) - np.exp(b - 1.96 * se)], [np.exp(b + 1.96 * se) - np.exp(b)]],
                     fmt='o', color=col, capsize=3, ms=4)
        ax2.text(np.exp(b), k + 0.22, f'{np.exp(b):.2f}', ha='center', fontsize=7, color=col)
    ax2.axvline(1, color=sp.INK2, lw=0.7, ls='--')
    ax2.set_xscale('log')
    ax2.set_xticks([0.2, 0.5, 1, 2], ['0.2', '0.5', '1', '2'])
    ax2.set_yticks([0, 1], [e[0] for e in est], fontsize=6.8)
    ax2.set_ylim(-0.6, 1.6)
    ax2.set_xlabel('移植的 HR（95% CI）')
    ax2.grid(axis='y', visible=False)
    ax2.set_title('(b) 两种分析的结果', fontsize=8)
    sp.save(fig, FIG / 'c6_immortal')


def remission_sex_hr():
    """练习：按书中输出绘制性别的 HR(t)——15 周 Heaviside 模型 vs Sex×Time 模型。"""
    t = np.linspace(0.01, 25, 300)
    fig, ax = plt.subplots(figsize=(4.6, 2.4))
    ax.step([0, 15, 25], [np.exp(0.358), np.exp(-0.182), np.exp(-0.182)], where='post', color=sp.VERMILLION,
            lw=1.6, label='两个 Heaviside 函数（以 15 周为界）')
    ax.plot(t, np.exp(1.820 - 0.345 * t), color=sp.BLUE, lw=1.5, label=r'Sex $\times$ Time：$\exp(1.820-0.345t)$')
    ax.axhline(1, color=sp.INK2, lw=0.7, ls='--')
    for tv in (8, 16):
        ax.plot(tv, np.exp(1.820 - 0.345 * tv), 'o', color=sp.BLUE, ms=3.5)
        ax.text(tv + 0.6, np.exp(1.820 - 0.345 * tv) * 1.15, f't={tv}: {np.exp(1.820 - 0.345 * tv):.2f}', fontsize=6.8)
    ax.set_yscale('log')
    ax.set_yticks([0.01, 0.1, 1, 5], ['0.01', '0.1', '1', '5'])
    ax.set_xlim(0, 25)
    ax.set_xlabel('t（周）')
    ax.set_ylabel('女 vs 男的 HR(t)')
    ax.legend(fontsize=6.8, loc='lower left')
    sp.save(fig, FIG / 'c6_remission_sex_hr')


if __name__ == '__main__':
    hr_shapes()
    addicts_hr()
    immortal_time()
    remission_sex_hr()
