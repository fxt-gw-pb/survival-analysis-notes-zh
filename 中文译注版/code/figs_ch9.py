"""第 9 章重绘与补充图。运行：python3 code/figs_ch9.py

累积发生率（CIC）按原书第 VI 节的公式计算：CIC_c(t_f) = Σ S(t_{f-1}) · m_cf / n_f，S 为全死因 KM。
Byar 数据见 code/data/byar.csv（由 code/ch9_check.R 生成）；Rx 的估计值来自 ch9_check.R，与书中输出一致。
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
import sci_palette as sp  # noqa: E402

sp.apply(font_size=8)
FIG = ROOT / 'figures'
DATA = ROOT / 'code' / 'data'
COL_RX = {0: sp.VERMILLION, 1: sp.BLUE}            # 安慰剂或 0.2 mg / 1.0 或 5.0 mg，与前几章“对照橙红、治疗蓝”一致
COL_CAUSE = {1: sp.ORANGE, 2: sp.PURPLE, 3: sp.SKY}  # Cancer / CVD / Other


def cic_table(time, cause, c):
    """返回 (t_f, n_f, m_cf, S(t_{f-1}), CIC_c(t_f)) 各列；时间点取所有观测时间。"""
    time = np.asarray(time, float)
    cause = np.asarray(cause, int)
    S, C, rows = 1.0, 0.0, []
    for tf in np.unique(time):
        n = np.sum(time >= tf)
        m = np.sum((time == tf) & (cause == c)) if c is not None else 0
        mall = np.sum((time == tf) & (cause > 0))
        C += S * m / n
        rows.append((tf, n, m, S, C))
        S *= 1 - mall / n
    return pd.DataFrame(rows, columns=['t', 'n', 'm', 'Sprev', 'CIC'])


def km_risk(time, cause, c):
    """1 − KM_c：把其他死因当作删失（“删失法”）。"""
    time = np.asarray(time, float)
    cause = np.asarray(cause, int)
    S, rows = 1.0, []
    for tf in np.unique(time):
        n = np.sum(time >= tf)
        m = np.sum((time == tf) & (cause == c))
        S *= 1 - m / n
        rows.append((tf, 1 - S))
    return pd.DataFrame(rows, columns=['t', 'risk'])


def _step(ax, t, y, **kw):
    ax.step(np.r_[0, t], np.r_[0, y], where='post', **kw)


def hypo100():
    """第 VI 节开头的假想研究：100 人，第 3 月 99 人死于 CVD，第 5 月 1 人死于癌症。"""
    time = np.r_[np.full(99, 3.0), 5.0]
    cause = np.r_[np.full(99, 2), 1]
    fig, ax = plt.subplots(figsize=(4.4, 2.4))
    k = km_risk(time, cause, 1)
    _step(ax, np.r_[k.t, 6], np.r_[k.risk, k.risk.iloc[-1]], color=sp.VERMILLION, lw=1.6, ls='--',
          label=r"癌症：$1-\mathrm{KM}$（把 CVD 死亡当删失）")
    for c, lab, ls in [(1, '癌症：CIC（边际概率）', '-'), (2, 'CVD：CIC', ':')]:
        tb = cic_table(time, cause, c)
        _step(ax, np.r_[tb.t, 6], np.r_[tb.CIC, tb.CIC.iloc[-1]], color=COL_CAUSE[c] if c == 2 else sp.BLUE, lw=1.6,
              ls=ls, label=lab)
    ax.set_xlim(0, 6)
    ax.set_ylim(-0.02, 1.05)
    ax.set_xlabel('t（月）')
    ax.set_ylabel('至 t 时的累积“风险”')
    ax.legend(fontsize=6.6, loc='center left', bbox_to_anchor=(1.01, 0.5))
    sp.save(fig, FIG / 'c9_hypo100')


HYPO24 = {1: [0.7, 3, 4.9, 6, 6, 6.9, 10, 10.8, 17.1, 20.3],
          2: [1.5, 2.8, 3.8, 4.7, 7, 10, 10, 11.2],
          0: [3.2, 7.6, 10, 11, 15, 24.4]}


def hypo24():
    """第 VI、VII 节的假想研究（24 名头颈癌放疗患者）：CIC_ca 与 1−KM_ca；CPC_ca。"""
    time = np.concatenate([HYPO24[k] for k in (1, 2, 0)])
    cause = np.concatenate([np.full(len(HYPO24[k]), k) for k in (1, 2, 0)])
    ca, oth, k = cic_table(time, cause, 1), cic_table(time, cause, 2), km_risk(time, cause, 1)
    cpc = ca.CIC / (1 - oth.CIC)
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(6.6, 2.5))
    _step(a1, np.r_[k.t, 24.4], np.r_[k.risk, k.risk.iloc[-1]], color=sp.VERMILLION, lw=1.5, ls='--', label='$1-\\mathrm{KM}_{ca}$')
    _step(a1, np.r_[ca.t, 24.4], np.r_[ca.CIC, ca.CIC.iloc[-1]], color=sp.BLUE, lw=1.6, label='$\\mathrm{CIC}_{ca}$')
    _step(a1, np.r_[oth.t, 24.4], np.r_[oth.CIC, oth.CIC.iloc[-1]], color=sp.CONTEXT, lw=1.2, ls=':', label='$\\mathrm{CIC}_{oth}$')
    a1.set_title(r"(a) 累积发生率与 $1-\mathrm{KM}$", loc='left')
    a1.legend(fontsize=6.8, loc='upper left')
    _step(a2, np.r_[ca.t, 24.4], np.r_[cpc, cpc.iloc[-1]], color=sp.GREEN, lw=1.6, label='$\\mathrm{CPC}_{ca}$')
    a2.plot([0, 10, 10], [0.445, 0.445, 0], color=sp.CONTEXT, lw=0.8, ls=':')
    a2.annotate('t = 10：0.445', (10, 0.445), xytext=(12.5, 0.33), fontsize=6.8, color=sp.INK2,
                arrowprops=dict(arrowstyle='-', color=sp.CONTEXT, lw=0.6))
    a2.set_title('(b) 条件概率曲线 $\\mathrm{CPC}_{ca}=\\mathrm{CIC}_{ca}/(1-\\mathrm{CIC}_{oth})$', loc='left')
    for ax in (a1, a2):
        ax.set_xlim(0, 25)
        ax.set_xticks([0, 6, 12, 18, 24])
        ax.set_ylim(-0.02, 1.0)
        ax.set_xlabel('月')
    a1.set_ylabel('死亡比例')
    fig.subplots_adjust(wspace=0.28)
    sp.save(fig, FIG / 'c9_hypo24')


def byar():
    return pd.read_csv(DATA / 'byar.csv')


def byar_cic():
    """Byar 数据（全部 502 人）：(a) 癌症死亡的 CIC，(b) 癌症死亡的 CPC，按 Rx 分组。"""
    d = byar()
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(6.6, 2.6))
    lab = {0: '安慰剂或 0.2 mg DES（Rx=0）', 1: '1.0 或 5.0 mg DES（Rx=1）'}
    for g in (0, 1):
        s = d[d.Rx == g]
        ca = cic_table(s.time, s.cause, 1)
        oth = cic_table(s.time, np.where(s.cause >= 2, 2, s.cause), 2)
        cpc = ca.CIC / (1 - oth.CIC)
        _step(a1, ca.t, ca.CIC, color=COL_RX[g], lw=1.5, label=lab[g])
        _step(a2, ca.t, cpc, color=COL_RX[g], lw=1.5, label=lab[g])
    a1.set_title('(a) 癌症死亡的累积发生率 $\\mathrm{CIC}_{ca}$', loc='left')
    a2.set_title('(b) 癌症死亡的条件概率 $\\mathrm{CPC}_{ca}$', loc='left')
    for ax in (a1, a2):
        ax.set_xlim(0, 76)
        ax.set_xticks(range(0, 73, 12))
        ax.set_xlabel('自随机化起的月数')
    a1.set_ylim(0, 0.5)
    a2.set_ylim(0, 0.8)
    a1.set_ylabel('死亡比例')
    a1.legend(fontsize=6.6, loc='upper left')
    fig.subplots_adjust(wspace=0.25)
    sp.save(fig, FIG / 'c9_byar_cic')


def byar_stacked():
    """Byar 数据：各死因 CIC 叠加，加上全死因 KM 生存，正好等于 1。"""
    d = byar()
    fig, axes = plt.subplots(1, 2, figsize=(6.6, 2.6), sharey=True)
    names = {1: '癌症', 2: 'CVD', 3: '其他'}
    for ax, g in zip(axes, (0, 1)):
        s = d[d.Rx == g]
        tabs = {c: cic_table(s.time, s.cause, c) for c in (1, 2, 3)}
        t = tabs[1].t.values
        ys = [tabs[c].CIC.values for c in (1, 2, 3)]
        surv = 1 - np.sum(ys, axis=0)
        ax.stackplot(np.r_[0, t], *[np.r_[0, y] for y in ys], np.r_[1, surv], step='post',
                     colors=[COL_CAUSE[1], COL_CAUSE[2], COL_CAUSE[3], sp.GRID], alpha=0.9,
                     labels=[f'CIC：{names[c]}死亡' for c in (1, 2, 3)] + ['仍存活（全死因 KM）'])
        ax.set_title('Rx = 0（安慰剂或 0.2 mg）' if g == 0 else 'Rx = 1（1.0 或 5.0 mg）', loc='left')
        ax.set_xlim(0, 76)
        ax.set_ylim(0, 1)
        ax.set_xticks(range(0, 73, 12))
        ax.set_xlabel('自随机化起的月数')
        ax.grid(False)
    axes[0].set_ylabel('概率')
    h, lab = axes[0].get_legend_handles_labels()
    fig.legend(h, lab, ncol=4, fontsize=6.6, loc='lower center', bbox_to_anchor=(0.5, -0.02))
    fig.subplots_adjust(bottom=0.3, wspace=0.08)
    sp.save(fig, FIG / 'c9_byar_stacked')


def sensitivity():
    """Rx 对癌症死亡的效应：独立性假定、两种最坏情形与 Fine–Gray 模型（系数与 SE 来自 ch9_check.R／书中输出）。"""
    rows = [('独立竞争风险（表 9.1）', -0.550, 0.170, sp.BLUE),
            ('最坏情形 (1)：CVD／其他死亡改记为癌症死亡', -0.185, 0.110, sp.INK2),
            ('最坏情形 (2)：CVD／其他死亡者活到 76 个月', -0.411, 0.169, sp.INK2),
            ('Fine–Gray 部分分布风险（表 9.10）', -0.414, 0.171, sp.GREEN)]
    fig, ax = plt.subplots(figsize=(5.6, 1.9))
    for i, (lab, b, s, c) in enumerate(rows):
        y = len(rows) - 1 - i
        ax.plot([np.exp(b - 1.96 * s), np.exp(b + 1.96 * s)], [y, y], color=c, lw=1.4)
        ax.scatter([np.exp(b)], [y], color=c, s=22, zorder=3)
        ax.text(1.62, y, f'{np.exp(b):.3f}', va='center', fontsize=6.8, color=sp.INK2)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([r[0] for r in rows][::-1], fontsize=7)
    ax.axvline(1, color=sp.CONTEXT, lw=0.8, ls='--')
    ax.set_xscale('log')
    ax.set_xticks([0.4, 0.6, 0.8, 1, 1.4])
    ax.set_xticklabels(['0.4', '0.6', '0.8', '1', '1.4'])
    ax.set_xlim(0.38, 1.75)
    ax.set_xlabel('Rx 对癌症死亡的风险比及 95% CI（对数刻度）')
    ax.grid(axis='y', visible=False)
    sp.save(fig, FIG / 'c9_sensitivity')


if __name__ == '__main__':
    hypo100()
    hypo24()
    byar_cic()
    byar_stacked()
    sensitivity()
