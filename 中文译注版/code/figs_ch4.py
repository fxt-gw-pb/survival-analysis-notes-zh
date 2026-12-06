"""第 4 章重绘与补充图。运行：python3 code/figs_ch4.py"""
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
FEM, MAL = sp.GREEN, sp.ORANGE  # 性别：女 / 男（第 4、5 章固定配色）
WBC = sp.ordinal(3)             # log WBC 低→高


def rem():
    df = st.remission()
    df['lwbc3'] = np.select([df.logwbc <= 2.30, df.logwbc <= 3.00], [0, 1], 2)
    return df


def km_ll(ax, t, d, color, label, ls='-', lw=1.5):
    tab = st.km(t, d)
    y = st.loglog(tab.S.values)
    x = tab.t.values
    ok = ~np.isnan(y)
    ax.step(x[ok], y[ok], where='post', color=color, ls=ls, lw=lw, label=label)


def transform_demo():
    """-ln(-ln S) 变换：两个数值例子。"""
    s = np.linspace(0.005, 0.995, 400)
    fig, ax = plt.subplots(figsize=(4.2, 2.3))
    ax.plot(s, st.loglog(s), color=sp.INK, lw=1.4)
    for sv, col in [(0.54, sp.BLUE), (0.25, sp.VERMILLION)]:
        yv = -np.log(-np.log(sv))
        ax.plot([sv, sv], [-2, yv], color=col, ls=':', lw=0.8)
        ax.plot([0, sv], [yv, yv], color=col, ls=':', lw=0.8)
        ax.plot(sv, yv, 'o', color=col, ms=4)
        ax.text(sv + 0.02, yv - 0.35, rf'$\hat S={sv}$ → {yv:.3f}', fontsize=7, color=col)
    ax.set_xlabel(r'$\hat S$')
    ax.set_ylabel(r'$-\ln(-\ln \hat S)$')
    ax.set_xlim(0, 1)
    ax.set_ylim(-2, 5)
    sp.save(fig, FIG / 'c4_transform')


def loglog_km():
    df = rem()
    fig, axes = plt.subplots(1, 3, figsize=(6.6, 2.4), sharey=True)
    km_ll(axes[0], df[df.Rx == 0].t, df[df.Rx == 0].d, TRT, '治疗（Rx＝0）')
    km_ll(axes[0], df[df.Rx == 1].t, df[df.Rx == 1].d, PLA, '安慰剂（Rx＝1）')
    axes[0].set_title('(a) 按 Rx：大致平行', fontsize=8)
    for k, nm, ls in [(0, '低', '-'), (1, '中', '--'), (2, '高', '-')]:
        g = df[df.lwbc3 == k]
        km_ll(axes[1], g.t, g.d, WBC[k], f'log WBC {nm}', ls=ls)
    axes[1].set_title('(b) 按 log WBC：大致平行', fontsize=8)
    km_ll(axes[2], df[df.sex == 1].t, df[df.sex == 1].d, FEM, '女（sex＝1）')
    km_ll(axes[2], df[df.sex == 0].t, df[df.sex == 0].d, MAL, '男（sex＝0）')
    axes[2].set_title('(c) 按性别：明显交叉', fontsize=8)
    for ax in axes:
        ax.set_xlim(0, 35)
        ax.set_xlabel('t（周）')
        ax.legend(fontsize=6.5, loc='upper right')
    axes[0].set_ylabel(r'$-\ln(-\ln \hat S)$')
    fig.tight_layout()
    sp.save(fig, FIG / 'c4_loglog_km')


def loglog_six():
    df = rem()
    fig, ax = plt.subplots(figsize=(4.6, 2.6))
    k = 1
    for rx, base, nm in [(0, TRT, '治疗'), (1, PLA, '安慰剂')]:
        for w, wn, ls in [(0, '低', ':'), (1, '中', '--'), (2, '高', '-')]:
            g = df[(df.Rx == rx) & (df.lwbc3 == w)]
            km_ll(ax, g.t, g.d, base, f'{k}：{nm}，log WBC {wn}（n={len(g)}）', ls=ls, lw=1.3)
            k += 1
    ax.set_xlim(0, 35)
    ax.set_xlabel('t（周）')
    ax.set_ylabel(r'$-\ln(-\ln \hat S)$')
    ax.legend(fontsize=6, loc='upper right', ncol=2)
    ax.set_ylim(-3, 4.5)
    sp.save(fig, FIG / 'c4_loglog_six')


def adj_curves(df, strat_col, cov_cols, xbar):
    """按 strat_col 分层、含 cov_cols 的 Cox 模型，在 xbar 处的各层调整生存曲线。"""
    b, ll, base = st.cox_fit(df.t, df.d, df[cov_cols].values, strata=df[strat_col].values)
    out = {}
    for s, (times, H0) in base.items():
        out[s] = (times, np.exp(-H0 * np.exp(np.dot(b, xbar))))
    return out, b


def loglog_adjusted():
    df = rem()
    fig, axes = plt.subplots(1, 3, figsize=(6.6, 2.4))
    c, _ = adj_curves(df, 'Rx', ['logwbc'], [df.logwbc.mean()])
    for s, col, nm in [(0, TRT, '治疗'), (1, PLA, '安慰剂')]:
        x, S = c[s]
        axes[0].step(x, st.loglog(S), where='post', color=col, label=nm)
    axes[0].set_title('(a) Rx 组，调整 log WBC', fontsize=8)
    c, _ = adj_curves(df, 'lwbc3', ['Rx'], [0.5])
    for s, nm, ls in [(0, '低', '-'), (1, '中', '--'), (2, '高', '-')]:
        x, S = c[s]
        axes[1].step(x, st.loglog(S), where='post', color=WBC[s], ls=ls, label=f'log WBC {nm}')
    axes[1].set_title('(b) log WBC 组，调整 Rx（Rx＝0.5）', fontsize=8)
    c, _ = adj_curves(df, 'sex', ['Rx', 'logwbc'], [0.5, df.logwbc.mean()])
    for s, col, nm in [(1, FEM, '女'), (0, MAL, '男')]:
        x, S = c[s]
        axes[2].step(x, st.loglog(S), where='post', color=col, label=nm)
    axes[2].set_title('(c) 性别，调整 Rx 与 log WBC', fontsize=8)
    for ax in axes:
        ax.set_xlim(0, 35)
        ax.set_xlabel('t（周）')
        ax.legend(fontsize=6.5, loc='upper right')
    axes[0].set_ylabel(r'$-\ln(-\ln \hat S_{\mathrm{adj}})$')
    fig.tight_layout()
    sp.save(fig, FIG / 'c4_loglog_adj')


def obs_exp(ax, df, col, groups, model_cols, values, colors, names):
    """观察（KM，粗线）与期望（Cox，细线）曲线。values: 每组代入模型的协变量值。"""
    b, ll, base = st.cox_fit(df.t, df.d, df[model_cols].values)
    times, H0 = base[0]
    for gv, xv, c, nm in zip(groups, values, colors, names):
        g = df[df[col] == gv]
        x, y = st.km_step(g.t, g.d)
        ax.step(x, y, where='post', color=c, lw=2.0, label=f'{nm}：观察')
        S = np.exp(-H0 * np.exp(np.dot(b, xv)))
        ax.step(np.r_[0, times, 35], np.r_[1, S, S[-1]], where='post', color=c, lw=0.9, ls='--',
                label=f'{nm}：期望')
    ax.set_xlim(0, 35)
    ax.set_ylim(0, 1.03)
    ax.set_xlabel('t（周）')
    return b


def oe_rx_sex():
    df = rem()
    fig, axes = plt.subplots(1, 2, figsize=(6.4, 2.5), sharey=True)
    obs_exp(axes[0], df, 'Rx', [0, 1], ['Rx'], [[0], [1]], [TRT, PLA], ['治疗', '安慰剂'])
    axes[0].set_title('(a) 按 Rx：观察与期望很接近', fontsize=8)
    obs_exp(axes[1], df, 'sex', [1, 0], ['sex'], [[1], [0]], [FEM, MAL], ['女', '男'])
    axes[1].set_title('(b) 按性别：观察曲线交叉，与期望差距大', fontsize=8)
    axes[0].set_ylabel(r'$\hat S(t)$')
    for ax in axes:
        ax.legend(fontsize=6.3, loc='upper right')
    fig.tight_layout()
    sp.save(fig, FIG / 'c4_oe_rx_sex')


def oe_wbc():
    df = rem()
    df['hi'] = (df.lwbc3 == 2).astype(int)
    df['med'] = (df.lwbc3 == 1).astype(int)
    means = df.groupby('lwbc3').logwbc.mean().values
    fig, axes = plt.subplots(1, 2, figsize=(6.4, 2.5), sharey=True)
    obs_exp(axes[0], df, 'lwbc3', [0, 1, 2], ['hi', 'med'], [[0, 0], [0, 1], [1, 0]], WBC, ['低', '中', '高'])
    axes[0].set_title('(a) 方法 1：两个哑变量', fontsize=8)
    obs_exp(axes[1], df, 'lwbc3', [0, 1, 2], ['logwbc'], [[m] for m in means], WBC,
            [f'低（{means[0]:.2f}）', f'中（{means[1]:.2f}）', f'高（{means[2]:.2f}）'])
    axes[1].set_title('(b) 方法 2：连续变量，代入组均值', fontsize=8)
    axes[0].set_ylabel(r'$\hat S(t)$')
    from matplotlib.lines import Line2D
    hs = [Line2D([], [], color=c, lw=2, label=f'log WBC {n}') for c, n in zip(WBC, ['低', '中', '高'])]
    hs += [Line2D([], [], color=sp.INK2, lw=2, label='粗实线＝观察（KM）'),
           Line2D([], [], color=sp.INK2, lw=0.9, ls='--', label='细虚线＝期望（Cox）')]
    fig.legend(handles=hs, loc='lower center', ncol=5, fontsize=6.5, bbox_to_anchor=(0.5, -0.02))
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    sp.save(fig, FIG / 'c4_oe_wbc')


def schoenfeld():
    """补充：Schoenfeld 残差对失效时间秩作图（模型含 Rx、log WBC、Sex）。"""
    df = rem()
    X = df[['Rx', 'logwbc', 'sex']].values.astype(float)
    b, ll, _ = st.cox_fit(df.t, df.d, X)
    t, d = df.t.values, df.d.values
    r = np.exp(X @ b)
    rows = []
    for i in np.where(d == 1)[0]:
        risk = t >= t[i]
        xbar = (X[risk] * r[risk, None]).sum(0) / r[risk].sum()
        rows.append((t[i], X[i] - xbar))
    tt = np.array([a for a, _ in rows])
    res = np.array([b_ for _, b_ in rows])
    from scipy import stats
    rk = stats.rankdata(tt)
    fig, axes = plt.subplots(1, 3, figsize=(6.6, 2.2), sharex=True)
    for j, (nm, col) in enumerate([('Rx', sp.INK2), ('log WBC', sp.INK2), ('Sex', sp.VERMILLION)]):
        ax = axes[j]
        ax.plot(rk, res[:, j], 'o', ms=3, color=col, alpha=0.8)
        k = np.polyfit(rk, res[:, j], 1)
        ax.plot(rk, np.polyval(k, rk), color=sp.BLUE, lw=1.2)
        rr, p = stats.pearsonr(rk, res[:, j])
        ax.set_title(f'{nm}：r＝{rr:.2f}，P＝{p:.3f}', fontsize=7.5)
        ax.axhline(0, color=sp.CONTEXT, lw=0.6)
        ax.set_xlabel('失效时间的秩')
    axes[0].set_ylabel('Schoenfeld 残差')
    fig.tight_layout()
    sp.save(fig, FIG / 'c4_schoenfeld')


def vets_ps():
    """练习 7、9：vets 数据表现状态高（≥50）与低（<50）的 log-log 图与观察/期望图。"""
    v = st.vets()
    v = v.rename(columns={'time': 't', 'status': 'd'})
    v['hi'] = (v.karno >= 50).astype(int)
    fig, axes = plt.subplots(1, 2, figsize=(6.4, 2.4))
    for h, col, nm in [(0, sp.VERMILLION, '低 PS（<50）'), (1, sp.BLUE, '高 PS（$\\geq$50）')]:
        g = v[v.hi == h]
        km_ll(axes[0], g.t, g.d, col, nm)
    axes[0].set_title('(a) log-log KM 曲线', fontsize=8)
    axes[0].set_ylabel(r'$-\ln(-\ln \hat S)$')
    axes[0].set_xlabel('t（天）')
    axes[0].legend(fontsize=6.5)
    b, ll, base = st.cox_fit(v.t, v.d, v[['hi']].values)
    times, H0 = base[0]
    for h, col, nm in [(0, sp.VERMILLION, '低 PS'), (1, sp.BLUE, '高 PS')]:
        g = v[v.hi == h]
        x, y = st.km_step(g.t, g.d)
        axes[1].step(x, y, where='post', color=col, lw=2, label=f'{nm}：观察')
        S = np.exp(-H0 * np.exp(b[0] * h))
        axes[1].step(np.r_[0, times], np.r_[1, S], where='post', color=col, lw=0.9, ls='--', label=f'{nm}：期望')
    axes[1].set_title('(b) 观察 vs 期望', fontsize=8)
    axes[1].set_xlabel('t（天）')
    axes[1].set_ylabel(r'$\hat S(t)$')
    axes[1].legend(fontsize=6.3)
    for ax in axes:
        ax.set_xlim(0, 1000)
    fig.tight_layout()
    sp.save(fig, FIG / 'c4_vets_ps')


if __name__ == '__main__':
    transform_demo()
    loglog_km()
    loglog_six()
    loglog_adjusted()
    oe_rx_sex()
    oe_wbc()
    schoenfeld()
    vets_ps()
    df = rem()
    print(df.groupby('lwbc3').logwbc.agg(['mean', 'count']))
    print(df.groupby(['Rx', 'lwbc3']).size())
