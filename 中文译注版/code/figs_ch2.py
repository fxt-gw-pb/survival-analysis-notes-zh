"""第 2 章重绘与补充图。运行：python3 code/figs_ch2.py"""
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


def step(ax, t, d, color, label, censor_marks=True, lw=1.5, ls='-'):
    x, y = st.km_step(t, d)
    ax.step(x, y, where='post', color=color, lw=lw, ls=ls, label=label)
    if censor_marks:
        tab = st.km(t, d)
        for c in np.asarray(t)[np.asarray(d) == 0]:
            s = tab.S[tab.t <= c].iloc[-1] if (tab.t <= c).any() else 1.0
            ax.plot(c, s, '|', ms=7, mew=1.1, color=color)


def km_with_risk_table():
    """两组 KM 曲线 + 风险人数表（补充：发表论文的标准画法）。"""
    df = st.remission()
    fig = plt.figure(figsize=(5.2, 3.3))
    ax = fig.add_axes([0.14, 0.33, 0.82, 0.62])
    axr = fig.add_axes([0.14, 0.05, 0.82, 0.14])
    for rx, col, nm in [(1, TRT, '第 1 组（治疗）'), (0, PLA, '第 2 组（安慰剂）')]:
        g = df[df.rx == rx]
        step(ax, g.t, g.d, col, nm)
    ax.set_xlim(0, 35)
    ax.set_ylim(0, 1.03)
    ax.set_ylabel(r'$\hat S(t)$')
    ax.set_xlabel('t（周）')
    ax.legend(loc='upper right', fontsize=7)
    ticks = np.arange(0, 36, 5)
    ax.set_xticks(ticks)
    for k, (rx, col, nm) in enumerate([(1, TRT, '治疗'), (0, PLA, '安慰剂')]):
        g = df[df.rx == rx]
        for x in ticks:
            axr.text(x, 1 - k, str(int((g.t >= x).sum())), ha='center', va='center', color=col, fontsize=7)
        axr.text(-1.2, 1 - k, nm, ha='right', va='center', color=col, fontsize=7)
    axr.set_xlim(0, 35)
    axr.set_ylim(-0.6, 1.6)
    axr.axis('off')
    axr.set_title('处于风险中的人数', fontsize=7, loc='left', fontweight='normal', color=sp.INK2)
    sp.save(fig, FIG / 'c2_km_risktable')


def km_placebo():
    df = st.remission()
    g = df[df.rx == 0]
    fig, ax = plt.subplots(figsize=(3.4, 2.4))
    step(ax, g.t, g.d, PLA, '第 2 组（安慰剂）', censor_marks=False)
    tab = st.km(g.t, g.d)
    for _, r in tab.iterrows():
        ax.plot(r.t, r.S, 'o', ms=2.5, color=PLA)
    ax.set_xlim(0, 25)
    ax.set_ylim(0, 1.03)
    ax.set_xlabel('t（周）')
    ax.set_ylabel(r'$\hat S(t)$')
    ax.set_title('安慰剂组：每一级台阶对应一个失效时间', fontsize=8)
    sp.save(fig, FIG / 'c2_km_placebo')


def cumulative_oe():
    """补充：安慰剂组的观察数与期望数随时间累积，最终 O2-E2 = 10.26。"""
    df = st.remission()
    tab, groups = st.risk_table(df.t, df.d, df.rx)
    m2, n2 = tab['m0'].values, tab['n0'].values
    mf = tab['m0'].values + tab['m1'].values
    nf = tab['n0'].values + tab['n1'].values
    e2 = n2 / nf * mf
    O, E = np.cumsum(m2), np.cumsum(e2)
    fig, axes = plt.subplots(1, 2, figsize=(6.4, 2.4))
    ax = axes[0]
    ax.step(tab.t, O, where='post', color=PLA, label='观察数累计 $O_2$')
    ax.step(tab.t, E, where='post', color=sp.CONTEXT, ls='--', label='期望数累计 $E_2$')
    ax.set_xlabel('t（周）')
    ax.set_ylabel('累计失效数')
    ax.set_title('(a) 安慰剂组：观察 vs 期望', fontsize=8)
    ax.legend(fontsize=7, loc='upper left')
    ax = axes[1]
    ax.bar(tab.t, m2 - e2, width=0.7, color=[PLA if v > 0 else TRT for v in m2 - e2])
    ax.step(tab.t, O - E, where='post', color=sp.INK, lw=1.2, label='累计 $O_2-E_2$')
    ax.axhline(0, color=sp.INK2, lw=0.6)
    ax.set_ylim(-2, 13)
    ax.annotate(f'$O_2-E_2={(O - E)[-1]:.2f}$', xy=(23, (O - E)[-1]), xytext=(12.5, 11.8), fontsize=7,
                arrowprops=dict(arrowstyle='->', lw=0.6))
    ax.set_xlabel('t（周）')
    ax.set_ylabel('$m_{2f}-e_{2f}$')
    ax.set_title('(b) 每个失效时间的 O-E（柱）与累计值（线）', fontsize=8)
    ax.legend(fontsize=7, loc='upper left')
    fig.tight_layout()
    sp.save(fig, FIG / 'c2_cumulative_oe')


def vets_ps():
    v = st.vets()
    v['ps3'] = np.select([v.karno <= 59, v.karno <= 74], [1, 2], 3)
    fig, ax = plt.subplots(figsize=(4.4, 2.6))
    ramp = sp.ordinal(3)
    labels = {1: '组 1：0–59（差）', 2: '组 2：60–74', 3: '组 3：75–100（好）'}
    for k, ls in zip([1, 2, 3], ['-', '--', '-']):
        g = v[v.ps3 == k]
        step(ax, g.time, g.status, ramp[k - 1], labels[k], lw=1.5, ls=ls)
    ax.set_xlim(0, 600)
    ax.set_ylim(0, 1.03)
    ax.set_xlabel('t（天）')
    ax.set_ylabel(r'$\hat S(t)$')
    ax.legend(fontsize=7, title='表现状态（Karnofsky 评分）', title_fontsize=7)
    sp.save(fig, FIG / 'c2_vets_ps')


def test_weights():
    """补充：不同检验在每个失效时间的权重（按最大值归一化），缓解数据合并样本。"""
    df = st.remission()
    tab, _ = st.risk_table(df.t, df.d, df.rx)
    mf = (tab.m0 + tab.m1).values
    nf = (tab.n0 + tab.n1).values
    s = np.cumprod(1 - mf / nf)
    sp_ = np.r_[1, s[:-1]]
    peto = np.cumprod(1 - mf / (nf + 1))
    W = {'Log-rank：$w=1$': np.ones_like(nf, float), 'Wilcoxon：$w=n_f$': nf.astype(float),
         'Tarone–Ware：$w=\\sqrt{n_f}$': np.sqrt(nf), 'Peto：$w=\\tilde S(t_{(f)})$': peto,
         'FH(0,1)：$w=1-\\hat S(t_{(f-1)})$': 1 - sp_}
    fig, ax = plt.subplots(figsize=(6.0, 2.4))
    cols = [sp.INK, sp.BLUE, sp.SKY, sp.GREEN, sp.VERMILLION]
    lss = ['-', '-', '--', ':', '-']
    for (nm, w), c, ls in zip(W.items(), cols, lss):
        ax.step(tab.t, w / w.max(), where='post', color=c, ls=ls, lw=1.4, label=nm)
    ax.set_xlabel('失效时间 $t_{(f)}$（周）')
    ax.set_ylabel('相对权重（最大值＝1）')
    ax.set_ylim(0, 1.08)
    ax.legend(fontsize=7, loc='center left', bbox_to_anchor=(1.01, 0.5))
    sp.save(fig, FIG / 'c2_test_weights')


def km_ci():
    df = st.remission()
    fig, ax = plt.subplots(figsize=(4.6, 2.7))
    for rx, col, nm in [(1, TRT, '第 1 组（治疗）'), (0, PLA, '第 2 组（安慰剂）')]:
        g = df[df.rx == rx]
        tab = st.greenwood(g.t, g.d)
        x = np.r_[0, tab.t, g.t.max()]
        y = np.r_[1, tab.S, tab.S.iloc[-1]]
        lo = np.r_[1, tab.lo, tab.lo.iloc[-1]]
        hi = np.r_[1, tab.hi, tab.hi.iloc[-1]]
        ax.fill_between(x, lo, hi, step='post', color=col, alpha=0.15, lw=0)
        ax.step(x, y, where='post', color=col, lw=1.5, label=nm)
    ax.set_xlim(0, 35)
    ax.set_ylim(0, 1.03)
    ax.set_xlabel('t（周）')
    ax.set_ylabel(r'$\hat S(t)$ 与 95% CI')
    ax.legend(fontsize=7)
    sp.save(fig, FIG / 'c2_km_ci')


def median_ci():
    """补充：Brookmeyer–Crowley 中位数置信区间的图示（安慰剂组）。"""
    df = st.remission()
    g = df[df.rx == 0]
    tab = st.greenwood(g.t, g.d)
    lhs = (tab.S - 0.5) ** 2
    rhs = 3.84 * tab['var']
    ok = lhs < rhs
    fig, ax = plt.subplots(figsize=(4.6, 2.4))
    ax.plot(tab.t, lhs, 'o-', color=sp.INK2, ms=3.5, lw=1, label=r'$(\hat S(t)-0.5)^2$')
    ax.plot(tab.t, rhs, 's--', color=sp.BLUE, ms=3.5, lw=1, label=r'$3.84\,\widehat{\mathrm{Var}}[\hat S(t)]$')
    ax.plot(tab.t[ok], lhs[ok], 'o', ms=6, mfc='none', mec=sp.VERMILLION, mew=1.3, label='不等式成立的时间点')
    ax.axvspan(4, 8, color=sp.VERMILLION, alpha=0.08)
    ax.text(6, 0.2, '95% CI：(4, 8)', ha='center', fontsize=7, color=sp.VERMILLION)
    ax.set_xlabel('有序失效时间 $t_{(f)}$（周）')
    ax.set_ylim(0, 0.27)
    ax.legend(fontsize=6.5, loc='upper center', bbox_to_anchor=(0.5, 1.0))
    sp.save(fig, FIG / 'c2_median_ci')


def ex_chr():
    ev = __import__('pandas').read_csv(ROOT / 'code' / 'data' / 'evans_chr.csv')
    fig, ax = plt.subplots(figsize=(4.2, 2.4))
    for k, col, nm in [(0, TRT, '第 1 组（CHR＝0）'), (1, PLA, '第 2 组（CHR＝1）')]:
        g = ev[ev.chr == k]
        step(ax, g.t, g.d, col, nm)
    ax.set_xlim(0, 13)
    ax.set_ylim(0, 1.03)
    ax.set_xlabel('t（年）')
    ax.set_ylabel(r'$\hat S(t)$')
    ax.legend(fontsize=7)
    sp.save(fig, FIG / 'c2_ex_chr')


def ex_lwbc3():
    df = st.remission()
    df['lwbc3'] = np.select([df.logwbc <= 2.30, df.logwbc <= 3.00], [1, 2], 3)
    fig, ax = plt.subplots(figsize=(4.2, 2.4))
    ramp = sp.ordinal(3)
    nm = {1: '组 1：log WBC 0–2.30（低）', 2: '组 2：2.31–3.00（中）', 3: '组 3：>3.00（高）'}
    for k, ls in zip([1, 2, 3], ['-', '--', '-']):
        g = df[df.lwbc3 == k]
        step(ax, g.t, g.d, ramp[k - 1], nm[k], ls=ls)
    ax.set_xlim(0, 35)
    ax.set_ylim(0, 1.03)
    ax.set_xlabel('t（周）')
    ax.set_ylabel(r'$\hat S(t)$')
    ax.legend(fontsize=7)
    sp.save(fig, FIG / 'c2_ex_lwbc3')


def test_vets_cell():
    v = st.vets()
    fig, axes = plt.subplots(1, 2, figsize=(6.4, 2.5), sharey=True)
    ax = axes[0]
    for k, col, nm in [(1, TRT, '大细胞（large）'), (0, PLA, '其他类型')]:
        g = v[(v.celltype == 'large') == bool(k)]
        step(ax, g.time, g.status, col, nm)
    ax.set_title('(a) 细胞类型 1：大细胞 vs 其他', fontsize=8)
    ax = axes[1]
    for (ct, nm), col in zip([('large', '大细胞'), ('adeno', '腺癌'), ('smallcell', '小细胞'),
                              ('squamous', '鳞癌')], sp.CATEGORICAL):
        g = v[v.celltype == ct]
        step(ax, g.time, g.status, col, nm, censor_marks=False)
    ax.set_title('(b) 四种细胞类型', fontsize=8)
    for ax in axes:
        ax.set_xlim(0, 1000)
        ax.set_xlabel('t（天）')
        ax.legend(fontsize=7)
    axes[0].set_ylabel(r'$\hat S(t)$')
    axes[0].set_ylim(0, 1.03)
    fig.tight_layout()
    sp.save(fig, FIG / 'c2_test_vets_cell')


if __name__ == '__main__':
    km_with_risk_table()
    km_placebo()
    cumulative_oe()
    vets_ps()
    test_weights()
    km_ci()
    median_ci()
    ex_chr()
    ex_lwbc3()
    test_vets_cell()
    df = st.remission()
    g = df[df.rx == 0]
    print(st.greenwood(g.t, g.d).round(4))
