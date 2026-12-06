"""第 8 章重绘与补充图。运行：python3 code/figs_ch8.py

膀胱癌数据的估计值来自 code/ch8_check.R（coxph，Breslow 处理结，稳健方差）与 code/ch8_frailty.py，均与书中输出一致；
除颤器数据（测验第 2 题）直接由 code/data/defib_cp.csv 计算。
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
sys.path.insert(0, str(ROOT / 'code'))
import sci_palette as sp  # noqa: E402
import survtools as st  # noqa: E402

sp.apply(font_size=8)
FIG = ROOT / 'figures'
DATA = ROOT / 'code' / 'data'
# 三个人与三种方法的颜色固定：Molly 蓝、Holly 橙红、Polly 绿；方法 CP 黑灰、SCP 蓝、GT 橙红、Marginal 绿
PCOL = {'M': sp.BLUE, 'H': sp.VERMILLION, 'P': sp.GREEN}
MCOL = {'CP': sp.INK2, 'SCP': sp.BLUE, 'GT': sp.VERMILLION, 'M': sp.GREEN, 'WF': sp.PURPLE}


def _event(ax, x, y, c, filled=True, size=26):
    ax.scatter([x], [y], s=size, marker='o', facecolor=c if filled else 'white', edgecolor=c, lw=1.1, zorder=4)


def alhal():
    """表 8.1：Al 与 Hal 的复发时间线（实心点＝复发，空心点＝随访结束而无事件），下方为 CP 格式的区间。"""
    fig, ax = plt.subplots(figsize=(5.6, 1.9))
    subj = [('Al（tx=1）', [3, 9, 21], 23, sp.BLUE, 1.0), ('Hal（tx=0）', [3, 15, 25], 25, sp.VERMILLION, 0.0)]
    for name, ev, end, c, y in subj:
        cuts = [0] + ev + ([end] if end > ev[-1] else [])
        for j in range(len(cuts) - 1):
            a, b = cuts[j], cuts[j + 1]
            ax.plot([a + 0.15, b - 0.15], [y, y], color=c, lw=2.2, solid_capstyle='butt')
            ax.text((a + b) / 2, y + 0.16, f'区间 {j + 1}', ha='center', va='bottom', fontsize=6.5, color=sp.INK2)
        for e in ev:
            _event(ax, e, y, c)
        if end > ev[-1]:
            _event(ax, end, y, c, filled=False)
        ax.text(-0.8, y, name, ha='right', va='center', fontsize=8)
    ax.set_xlim(-0.5, 26.5)
    ax.set_ylim(-0.45, 1.45)
    ax.set_yticks([])
    ax.spines['left'].set_visible(False)
    ax.set_xticks([0, 3, 9, 15, 21, 23, 25])
    ax.set_xlabel('自随访开始的时间（月）')
    ax.grid(axis='y', visible=False)
    fig.subplots_adjust(left=0.17)
    sp.save(fig, FIG / 'c8_alhal')


MHP = {'M': [(0, 100), (100, 105)], 'H': [(0, 30), (30, 50)], 'P': [(0, 20), (20, 60), (60, 85)]}
NAMES = {'M': 'Molly（tx=1）', 'H': 'Holly（tx=0）', 'P': 'Polly（tx=0）'}


def mhp_risksets():
    """第 2 层（第 2 次事件）的风险集：分层 CP、Gap Time、Marginal 三种方法下各人“处于风险中”的时间段。"""
    spans = {
        '分层 CP：自入组计时，第 1 次事件后才进入第 2 层': {k: v[1] for k, v in MHP.items()},
        'Gap Time：第 1 次事件后时钟归零': {k: (0, v[1][1] - v[1][0]) for k, v in MHP.items()},
        'Marginal：自入组起就处于第 2 次事件的风险中': {k: (0, v[1][1]) for k, v in MHP.items()},
    }
    fig, axes = plt.subplots(3, 1, figsize=(5.8, 4.4), sharex=True)
    for ax, (title, sp_) in zip(axes, spans.items()):
        for i, k in enumerate(['M', 'H', 'P']):
            a, b = sp_[k]
            y = 2 - i
            ax.plot([a, b], [y, y], color=PCOL[k], lw=3, solid_capstyle='butt', alpha=0.85)
            _event(ax, b, y, PCOL[k], size=30)
            ax.text(-3, y, NAMES[k], ha='right', va='center', fontsize=7)
        for k in ['M', 'H', 'P']:
            tf = sp_[k][1]
            n = sum(1 for j in 'MHP' if sp_[j][0] < tf <= sp_[j][1])
            ax.axvline(tf, color=sp.CONTEXT, lw=0.7, ls=':', zorder=1)
            ax.text(tf, 2.62, f't={tf:g}\nn={n}', ha='center', va='bottom', fontsize=6, color=sp.INK2)
        ax.set_title(title, loc='left', fontsize=7.5, pad=16)
        ax.set_yticks([])
        ax.set_ylim(-0.5, 2.6)
        ax.spines['left'].set_visible(False)
        ax.grid(axis='y', visible=False)
    axes[-1].set_xlim(-2, 112)
    axes[-1].set_xlabel('该方法所用的时间（天）')
    fig.subplots_adjust(left=0.2, hspace=0.85)
    sp.save(fig, FIG / 'c8_mhp_risksets')


def _km_xy(times, events, tmax):
    tab = st.km(times, events)
    return np.r_[0, tab['t'].values, tmax], np.r_[1, tab['S'].values, tab['S'].values[-1]]


def mhp_km():
    """Molly、Holly、Polly 的三条生存曲线：S1(t)、S2c(t)（Gap Time）、S2m(t)（Marginal）。"""
    curves = [
        ('$S_1(t)$：至第 1 次事件', [100, 30, 20], sp.INK2, '-'),
        ('$S_{2c}(t)$：第 1 次至第 2 次事件（Gap Time）', [5, 20, 40], sp.VERMILLION, '--'),
        ('$S_{2m}(t)$：入组至第 2 次事件（Marginal）', [105, 50, 60], sp.GREEN, '-.'),
    ]
    fig, ax = plt.subplots(figsize=(3.6, 2.4))
    for lab, t, c, ls in curves:
        x, y = _km_xy(t, [1, 1, 1], max(t))
        ax.step(x, y, where='post', color=c, lw=1.6, ls=ls, label=lab)
    ax.set_xlabel('t（天）')
    ax.set_ylabel('生存概率')
    ax.set_xlim(0, 112)
    ax.set_ylim(-0.02, 1.05)
    ax.set_yticks([0, 1 / 3, 2 / 3, 1])
    ax.set_yticklabels(['0', '0.33', '0.67', '1'])
    ax.legend(fontsize=6.8, loc='upper left', bbox_to_anchor=(1.01, 1.0))
    sp.save(fig, FIG / 'c8_mhp_km')


def bladder_forest():
    """膀胱癌数据：tx 的风险比与稳健 95% 置信区间。左：无交互作用模型（四种方法 + Weibull 共享脆弱）；右：交互作用 SC 模型各层。"""
    noint = [('CP', -0.4071, 0.2418), ('SCP', -0.3343, 0.1971), ('GT', -0.2695, 0.2081), ('M', -0.5799, 0.3034),
             ('WF', -0.458, 0.268)]
    lab = {'CP': '计数过程（CP）', 'SCP': '分层 CP', 'GT': 'Gap Time', 'M': 'Marginal',
           'WF': 'Weibull + 共享脆弱'}
    inter = {'SCP': [(-0.518, 0.307), (-0.460, 0.441), (0.117, 0.466), (-0.041, 0.515)],
             'GT': [(-0.518, 0.307), (-0.259, 0.402), (0.221, 0.620), (-0.195, 0.629)],
             'M': [(-0.518, 0.307), (-0.619, 0.364), (-0.700, 0.415), (-0.651, 0.490)]}
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.0, 2.6), gridspec_kw={'width_ratios': [1, 1.25]})
    for i, (k, b, s) in enumerate(noint):
        y = len(noint) - 1 - i
        lo, hi = np.exp(b - 1.96 * s), np.exp(b + 1.96 * s)
        a1.plot([lo, hi], [y, y], color=MCOL[k], lw=1.4)
        a1.scatter([np.exp(b)], [y], color=MCOL[k], s=24, zorder=3, marker='s' if k == 'WF' else 'o')
        a1.text(2.45, y, f'{np.exp(b):.2f} ({lo:.2f}, {hi:.2f})', va='center', fontsize=6.3, color=sp.INK2)
    a1.set_yticks(range(len(noint)))
    a1.set_yticklabels([lab[k] for k, _, _ in noint][::-1])
    a1.set_title('无交互作用模型', loc='left')
    off = {'SCP': 0.22, 'GT': 0, 'M': -0.22}
    for k, rows in inter.items():
        for g, (b, s) in enumerate(rows):
            y = 3 - g + off[k]
            a2.plot([np.exp(b - 1.96 * s), np.exp(b + 1.96 * s)], [y, y], color=MCOL[k], lw=1.2)
            a2.scatter([np.exp(b)], [y], color=MCOL[k], s=18, zorder=3, label=lab[k] if g == 0 else None)
    a2.set_yticks(range(4))
    a2.set_yticklabels([f'第 {g} 层' for g in (4, 3, 2, 1)])
    a2.set_title('交互作用 SC 模型：各层（第 g 次复发）', loc='left')
    a2.legend(fontsize=6.5, loc='upper left', ncol=1, bbox_to_anchor=(1.0, 1.0))
    for ax in (a1, a2):
        ax.set_xscale('log')
        ax.axvline(1, color=sp.CONTEXT, lw=0.8, ls='--')
        ax.set_xticks([0.2, 0.5, 1, 2, 4])
        ax.set_xticklabels(['0.2', '0.5', '1', '2', '4'])
        ax.set_xlabel('tx 的风险比（对数刻度）')
        ax.grid(axis='y', visible=False)
    a1.set_xlim(0.2, 2.4)
    a2.set_xlim(0.15, 4.5)
    fig.subplots_adjust(wspace=0.75)
    sp.save(fig, FIG / 'c8_bladder_forest')


def bladder_riskset():
    """膀胱癌数据：CP 格式下的风险集人数与“只看第 1 次事件”时的风险集人数。"""
    d = pd.read_csv(DATA / 'bladder_cp.csv')
    d = d[d.stop > d.start]
    tt = np.arange(0, 65)
    n_cp = [d[(d.start < t) & (d.stop >= t)].id.nunique() if t > 0 else d.id.nunique() for t in tt]
    first = d[d.int == 1]
    n_1 = [int(((first.stop >= t) if t > 0 else first.stop >= 0).sum()) for t in tt]
    fig, ax = plt.subplots(figsize=(4.6, 2.4))
    ax.step(tt, n_cp, where='post', color=sp.BLUE, lw=1.6, label='CP 格式：复发后仍留在风险集中')
    ax.step(tt, n_1, where='post', color=sp.VERMILLION, lw=1.4, ls='--', label='只分析第 1 次事件：失效即退出')
    ax.set_xlabel('自随访开始的时间（月）')
    ax.set_ylabel('风险集人数')
    ax.set_xlim(0, 64)
    ax.set_ylim(0, 90)
    ax.legend(fontsize=6.8, loc='upper right')
    sp.save(fig, FIG / 'c8_bladder_riskset')


def defib_km():
    """测验第 2 题：除颤器数据的 S1(t)、S2c(t)、S2m(t)（对应答案 o 的三张表）。"""
    d = pd.read_csv(DATA / 'defib_cp.csv').dropna()
    d['k'] = d.groupby('id').cumcount() + 1
    first = d[d.k == 1]
    second = d[d.k == 2]
    marg = []
    for _, s in d.groupby('id'):
        et = s.stop[s.event == 1].tolist()
        marg.append((et[1], 1) if len(et) >= 2 else (s.stop.max(), 0))
    marg = np.array(marg)
    curves = [('$S_1(t)$：入组至第 1 次电击', first.stop, first.event, sp.INK2, '-'),
              ('$S_{2c}(t)$：第 1 次至第 2 次电击（Gap Time）', second.stop - second.start, second.event, sp.VERMILLION, '--'),
              ('$S_{2m}(t)$：入组至第 2 次电击（Marginal）', marg[:, 0], marg[:, 1], sp.GREEN, '-.')]
    fig, ax = plt.subplots(figsize=(3.6, 2.4))
    for lab, t, e, c, ls in curves:
        x, y = _km_xy(np.asarray(t, float), np.asarray(e, int), float(np.max(t)))
        ax.step(x, y, where='post', color=c, lw=1.5, ls=ls, label=lab)
    ax.set_xlabel('t（天）')
    ax.set_ylabel('生存概率')
    ax.set_xlim(0, 100)
    ax.set_ylim(-0.02, 1.05)
    ax.legend(fontsize=6.6, loc='upper left', bbox_to_anchor=(1.01, 1.0))
    sp.save(fig, FIG / 'c8_defib_km')


def asc_km():
    """练习第 16–22 题答案：Allie、Sally、Callie 的 S1(t)、S2c(t)（Gap Time）、S2m(t)（Marginal），分三栏画。"""
    panels = [('第 17 题：$S_1(t)$', [70, 20, 10]), ('第 19 题：$S_{2c}(t)$（Gap Time）', [20, 10, 30]),
              ('第 21 题：$S_{2m}(t)$（Marginal）', [90, 30, 40])]
    fig, axes = plt.subplots(1, 3, figsize=(6.6, 1.9), sharey=True)
    for ax, (title, t) in zip(axes, panels):
        x, y = _km_xy(t, [1, 1, 1], max(t))
        ax.step(x, y, where='post', color=sp.BLUE, lw=1.5)
        ax.set_title(title, fontsize=7.5)
        ax.set_xlim(0, 105)
        ax.set_xticks([0, 20, 40, 60, 80, 100])
        ax.set_xlabel('t（周）')
    axes[0].set_ylim(-0.02, 1.05)
    axes[0].set_yticks([0, 1 / 3, 2 / 3, 1])
    axes[0].set_yticklabels(['0', '0.33', '0.67', '1'])
    fig.subplots_adjust(wspace=0.12)
    sp.save(fig, FIG / 'c8_asc_km')


if __name__ == '__main__':
    alhal()
    mhp_risksets()
    mhp_km()
    bladder_forest()
    bladder_riskset()
    defib_km()
    asc_km()
