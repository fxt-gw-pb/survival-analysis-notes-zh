"""第 5 章重绘与补充图。运行：python3 code/figs_ch5.py"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
sys.path.insert(0, str(ROOT / 'code'))
import sci_palette as sp  # noqa: E402
import survtools as st  # noqa: E402

sp.apply(font_size=8)
FIG = ROOT / 'figures'
TRT, PLA = sp.BLUE, sp.VERMILLION


def adj_curves_sc():
    """按性别分层、含 log WBC 与 Rx 的 SC 模型：四条调整生存曲线（log WBC 取总均值）。"""
    df = st.remission()
    b, ll, base = st.cox_fit(df.t, df.d, df[['logwbc', 'Rx']].values, strata=df.sex.values)
    xbar = df.logwbc.mean()
    fig, ax = plt.subplots(figsize=(4.8, 2.7))
    for sex, ls, sn in [(1, '-', '女'), (0, '--', '男')]:
        times, H0 = base[sex]
        for rx, col, rn in [(0, TRT, '治疗'), (1, PLA, '安慰剂')]:
            S = np.exp(-H0 * np.exp(b[0] * xbar + b[1] * rx))
            ax.step(np.r_[0, times, 35], np.r_[1, S, S[-1]], where='post', color=col, ls=ls, lw=1.5,
                    label=f'{rn}，{sn}')
    ax.set_xlim(0, 35)
    ax.set_ylim(0, 1.03)
    ax.set_xlabel('t（周）')
    ax.set_ylabel(r'$\hat S_g(t,\mathbf{X})$')
    ax.legend(fontsize=7, ncol=2, loc='upper right')
    sp.save(fig, FIG / 'c5_adj_curves')
    return b, ll


def coef_by_sex():
    """补充：女、男分开拟合与分层（无交互）模型的系数及 95% CI（数值见 code/ch4_5_check.R 输出）。"""
    rows = [  # (变量, 模型, 系数, 标准误)
        ('log WBC', '女（n=20）', 1.639, 0.519), ('log WBC', '男（n=22）', 1.170, 0.499),
        ('log WBC', '分层，无交互', 1.390, 0.338),
        ('Rx', '女（n=20）', 1.859, 0.729), ('Rx', '男（n=22）', 0.267, 0.566),
        ('Rx', '分层，无交互', 0.931, 0.472)]
    cols = {'女（n=20）': sp.GREEN, '男（n=22）': sp.ORANGE, '分层，无交互': sp.INK}
    fig, ax = plt.subplots(figsize=(4.8, 2.3))
    y = 0
    ticks, labels = [], []
    for var in ['log WBC', 'Rx']:
        for v, m, b, se in [r for r in rows if r[0] == var]:
            ax.errorbar(b, y, xerr=1.96 * se, fmt='o', color=cols[m], ms=4, capsize=2, lw=1.1)
            ax.text(b, y + 0.28, f'{b:.2f}', ha='center', fontsize=6.5, color=cols[m])
            ticks.append(y)
            labels.append(f'{var}：{m}')
            y -= 1
        y -= 0.6
    ax.axvline(0, color=sp.INK2, lw=0.7, ls='--')
    ax.set_yticks(ticks, labels)
    ax.set_xlabel('回归系数 β 及 95% CI')
    ax.grid(axis='y', visible=False)
    sp.save(fig, FIG / 'c5_coef_sex')


def graphical_view():
    """第 VI 节：四种模型下 log-log 曲线的示意图（参数为示意取值）。"""
    t = np.linspace(1, 30, 200)
    base_f = np.log(0.05 * t)              # 女性基线 ln(-ln S0)
    base_m_ph = base_f + 1.3               # PH 成立时男性只差常数
    base_m_np = np.log(0.012 * t ** 1.6)   # PH 不成立：男性基线形状不同
    panels = [
        ('(a) PH 成立，无交互', base_m_ph, 0.7, 0.7),
        ('(b) PH 成立，有 RX×SEX 交互', base_m_ph, 0.3, 1.1),
        ('(c) 按 SEX 分层，无交互', base_m_np, 0.7, 0.7),
        ('(d) 按 SEX 分层，有交互', base_m_np, 0.3, 1.1)]
    fig, axes = plt.subplots(1, 4, figsize=(6.8, 2.1), sharey=True)
    for ax, (title, bm, ef, em) in zip(axes, panels):
        ax.plot(t, base_f, color=sp.GREEN, lw=1.2, label='女，RX=0')
        ax.plot(t, base_f + ef, color=sp.GREEN, lw=1.2, ls='--', label='女，RX=1')
        ax.plot(t, bm, color=sp.ORANGE, lw=1.2, label='男，RX=0')
        ax.plot(t, bm + em, color=sp.ORANGE, lw=1.2, ls='--', label='男，RX=1')
        ax.set_title(title, fontsize=7)
        ax.set_xticks([])
        ax.set_xlabel('t')
    axes[0].set_ylabel(r'$\ln(-\ln S(t))$')
    axes[0].set_yticks([])
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, loc='lower center', ncol=4, fontsize=6.5, bbox_to_anchor=(0.5, -0.02))
    fig.tight_layout(rect=(0, 0.1, 1, 1))
    sp.save(fig, FIG / 'c5_graphical_view')


def vets_sz():
    """练习 12：vets 数据按 SZ（小细胞 × PSbin）分层、调整治疗/病程/年龄/既往治疗后的 log-log 曲线。"""
    v = st.vets().rename(columns={'time': 't', 'status': 'd'})
    v['small'] = (v.celltype == 'smallcell').astype(int)
    v['psbin'] = (v.karno >= 60).astype(int)
    v['SZ'] = v.small + 2 * v.psbin
    cols = ['trt', 'diagtime', 'age', 'prior']
    b, ll, base = st.cox_fit(v.t, v.d, v[cols].values, strata=v.SZ.values)
    xbar = v[cols].mean().values
    names = {0: '非小细胞，PS 低', 1: '小细胞，PS 低', 2: '非小细胞，PS 高', 3: '小细胞，PS 高'}
    colors = {0: sp.VERMILLION, 1: sp.ORANGE, 2: sp.BLUE, 3: sp.SKY}
    fig, ax = plt.subplots(figsize=(4.6, 2.6))
    for g in range(4):
        times, H0 = base[g]
        S = np.exp(-H0 * np.exp(np.dot(b, xbar)))
        ax.step(times, st.loglog(S), where='post', color=colors[g], lw=1.4, label=f'{names[g]}（n={int((v.SZ == g).sum())}）')
    ax.set_xlabel('t（天）')
    ax.set_ylabel(r'$-\ln(-\ln \hat S_{\mathrm{adj}})$')
    ax.set_xlim(0, 1000)
    ax.legend(fontsize=6.5)
    sp.save(fig, FIG / 'c5_vets_sz')
    return b, ll


if __name__ == '__main__':
    print('SC sex:', adj_curves_sc())
    coef_by_sex()
    graphical_view()
    print('SZ:', vets_sz())
