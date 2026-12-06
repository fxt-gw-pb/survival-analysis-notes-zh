"""第 4 章延伸的补充图（缓解数据，Rx + log WBC，Breslow）。先运行 Rscript code/collett_ch4.R 生成 code/data/x4_*.csv。
运行：python3 code/collett_ch4_figs.py"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from statsmodels.nonparametric.smoothers_lowess import lowess

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
import sci_palette as sp  # noqa: E402

sp.apply(font_size=8)
FIG = ROOT / 'figures'
D = ROOT / 'code' / 'data'
rem = pd.read_csv(D / 'x4_remission_resid.csv')
TRT, PLA = sp.BLUE, sp.VERMILLION
col = np.where(rem.Rx == 0, TRT, PLA)


def coxsnell():
    fig, axes = plt.subplots(1, 2, figsize=(6.2, 2.6), sharey=True)
    for ax, fn, ttl in zip(axes, ['x4_remission_coxsnell.csv', 'x4_remission_coxsnell_rxonly.csv'],
                           ['(a) Rx + log WBC', '(b) 只含 Rx（遗漏 log WBC）']):
        cs = pd.read_csv(D / fn)
        cs = cs[np.isfinite(cs.H)]
        ax.plot([0, 3.5], [0, 3.5], color=sp.CONTEXT, lw=1, ls='--')
        ax.plot(cs.r, cs.H, 'o', ms=3.2, color=sp.FOCAL)
        ax.set_xlim(0, 3.6); ax.set_ylim(0, 3.6)
        ax.set_xlabel('Cox–Snell 残差 $r_{Ci}$'); ax.set_title(ttl, fontsize=8)
    axes[0].set_ylabel(r'残差的累积风险 $-\ln\hat S(r_{Ci})$')
    fig.tight_layout()
    sp.save(fig, FIG / 'x4_coxsnell')


def deviance_vs_risk():
    fig, ax = plt.subplots(figsize=(4.4, 2.8))
    ax.axhline(0, color=sp.CONTEXT, lw=0.8)
    for rx, c, nm in [(0, TRT, '新治疗（Rx = 0）'), (1, PLA, '安慰剂（Rx = 1）')]:
        g = rem[rem.Rx == rx]
        ax.scatter(g.risk, g.rD, s=14, color=c, label=nm, marker='o' if rx == 0 else 's')
    for _, r in rem.iterrows():
        if abs(r.rD) > 1.35:
            ax.annotate(f'{int(r.id)}', (r.risk, r.rD), textcoords='offset points', xytext=(4, 2), fontsize=6.5, color=sp.INK2)
    ax.set_xlabel(r'风险评分 $\hat\beta_1\mathrm{Rx}+\hat\beta_2\log\mathrm{WBC}$')
    ax.set_ylabel('偏差残差 $r_{Di}$')
    ax.legend(fontsize=6.5, loc='upper right')
    sp.save(fig, FIG / 'x4_deviance_risk')


def functional_form():
    fig, axes = plt.subplots(1, 2, figsize=(6.2, 2.6), sharey=True)
    wbc = np.exp(rem.logwbc)
    for ax, x, lab in zip(axes, [rem.logwbc, wbc], ['log WBC', r'WBC（$=e^{\log\mathrm{WBC}}$）']):
        ax.axhline(0, color=sp.CONTEXT, lw=0.8)
        ax.scatter(x, rem.rM1, s=12, color=col, alpha=0.85)
        sm = lowess(rem.rM1, x, frac=0.7)
        ax.plot(sm[:, 0], sm[:, 1], color=sp.INK, lw=1.4)
        ax.set_xlabel(lab)
    axes[0].set_ylabel('只含 Rx 的模型的鞅残差')
    axes[0].set_title('(a) 对 log WBC 作图', fontsize=8)
    axes[1].set_title('(b) 对 WBC 本身作图', fontsize=8)
    fig.tight_layout()
    sp.save(fig, FIG / 'x4_functional_form')


def influence():
    fig, axes = plt.subplots(1, 3, figsize=(6.6, 2.4))
    r = rem.sort_values('rank')
    for ax, a, e, ttl in [(axes[0], 'db_rx', 'ex_rx', '(a) Rx 的 delta-beta'), (axes[1], 'db_lw', 'ex_lw', '(b) log WBC 的 delta-beta')]:
        ax.axhline(0, color=sp.CONTEXT, lw=0.8)
        ax.plot(r['rank'], r[e], 'x', ms=4, color=sp.CONTEXT, label='精确（删去后重拟合）')
        ax.plot(r['rank'], r[a], 'o', ms=3, color=sp.FOCAL, label='近似（得分残差）')
        ax.set_xlabel('生存时间的秩'); ax.set_title(ttl, fontsize=8)
    axes[0].legend(fontsize=6, loc='lower left')
    axes[2].plot(r['rank'], r['lmax'], 'o', ms=3, color=sp.FOCAL)
    for _, row in r.iterrows():
        if row.lmax > 0.3:
            axes[2].annotate(f'{int(row.id)}', (row['rank'], row.lmax), textcoords='offset points', xytext=(4, 0), fontsize=6.5, color=sp.INK2)
    axes[2].set_xlabel('生存时间的秩'); axes[2].set_title(r'(c) $|l_{\max}|$', fontsize=8)
    for _, row in r.iterrows():
        if abs(row.db_lw) > 0.11:
            axes[1].annotate(f'{int(row.id)}', (row['rank'], row.db_lw), textcoords='offset points', xytext=(4, -2), fontsize=6.5, color=sp.INK2)
    fig.tight_layout()
    sp.save(fig, FIG / 'x4_influence')


def schoenfeld_beta_t():
    ss = pd.read_csv(D / 'x4_remission_ssch.csv')
    fig, axes = plt.subplots(1, 2, figsize=(6.2, 2.6))
    for ax, c, b, ttl in [(axes[0], 'rx', 1.294, 'Rx'), (axes[1], 'lw', 1.604, 'log WBC')]:
        ax.scatter(ss.t, ss[c], s=12, color=sp.FOCAL, alpha=0.8)
        sm = lowess(ss[c], ss.t, frac=0.8)
        ax.plot(sm[:, 0], sm[:, 1], color=sp.INK, lw=1.4, label='LOWESS 平滑')
        ax.axhline(b, color=sp.VERMILLION, lw=1, ls='--', label=rf'$\hat\beta={b}$')
        ax.axhline(0, color=sp.CONTEXT, lw=0.6)
        ax.set_xlabel('t（周）'); ax.set_title(rf'$\hat\beta(t)$：{ttl}', fontsize=8)
        ax.legend(fontsize=6.5, loc='upper right')
    axes[0].set_ylabel(r'缩放 Schoenfeld 残差 $+\ \hat\beta$')
    fig.tight_layout()
    sp.save(fig, FIG / 'x4_schoenfeld_beta')


if __name__ == '__main__':
    coxsnell(); deviance_vs_risk(); functional_form(); influence(); schoenfeld_beta_t()
