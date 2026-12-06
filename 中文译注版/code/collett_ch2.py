"""第 2 章延伸（取材自 Collett 第 2 章）：寿命表估计、Nelson-Aalen、风险函数估计、百分位数、分层与趋势 log-rank。
运行：python3 code/collett_ch2.py   （打印全部数字，并生成 figures/x2_*.pdf）"""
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
TRT, PLA = sp.BLUE, sp.VERMILLION
pd.set_option('display.width', 160)


def life_table(t, d, cuts):
    """精算（寿命表）估计：n' = n - c/2，S* = prod (n'-d)/n'；寿命表风险 h* = d / ((n' - d/2) tau)。"""
    t = np.asarray(t, float); d = np.asarray(d, int)
    rows, s = [], 1.0
    for a, b in zip(cuts[:-1], cuts[1:]):
        n = int(np.sum(t >= a))
        inside = (t >= a) & (t < b)
        dj = int(np.sum(inside & (d == 1))); cj = int(np.sum(inside & (d == 0)))
        n1 = n - cj / 2
        p = (n1 - dj) / n1 if n1 > 0 else np.nan
        tau = b - a
        h = dj / ((n1 - dj / 2) * tau) if n1 > 0 else np.nan
        s *= p
        rows.append((f'{a:g}–', n, dj, cj, n1, p, s, h))
    df = pd.DataFrame(rows, columns=['区间', 'n', 'd', 'c', "n'", 'p', 'S*(区间末)', 'h*'])
    return df


def nelson_aalen(t, d):
    tab = st.km(t, d)
    tab['m/n'] = tab.m / tab.n
    tab['H_NA'] = tab['m/n'].cumsum()
    tab['S_NA'] = np.exp(-tab.H_NA)
    tab['H_KM'] = -np.log(tab.S.where(tab.S > 0))
    return tab


def kernel_hazard(t, d, grid, b):
    """Epanechnikov 核平滑：h~(t) = (1/b) sum K((t - t_j)/b) d_j/n_j。"""
    tab = st.km(t, d)
    inc = (tab.m / tab.n).values; tj = tab.t.values
    out = []
    for x in grid:
        u = (x - tj) / b
        k = np.where(np.abs(u) < 1, 0.75 * (1 - u ** 2), 0.0)
        out.append((k * inc).sum() / b)
    return np.array(out)


def percentile(tab, p):
    """Collett 的定义：S(t) < 1 - p/100 的最小失效时间（S 恰好等于时取区间中点，这里不会出现）。"""
    hit = tab[tab.S < 1 - p / 100]
    return None if hit.empty else float(hit.t.iloc[0])


def main():
    rem = st.remission()
    g1 = rem[rem.rx == 1]; g0 = rem[rem.rx == 0]

    print('=== (a) 寿命表估计：治疗组，5 周一段 ===')
    lt = life_table(g1.t, g1.d, [0, 5, 10, 15, 20, 25, 30, 40])
    print(lt.round(4).to_string(index=False))
    print('末端 S* =', np.prod(lt.p))
    lt0 = life_table(g0.t, g0.d, [0, 5, 10, 15, 20, 25])
    print('安慰剂组寿命表：'); print(lt0.round(4).to_string(index=False))

    print('\n=== (b) Nelson-Aalen：安慰剂组 ===')
    na0 = nelson_aalen(g0.t, g0.d)
    print(na0.round(4).to_string(index=False))
    na1 = nelson_aalen(g1.t, g1.d)
    print('治疗组：'); print(na1.round(4).to_string(index=False))

    print('\n=== (d) 百分位数与 Collett 的中位数 SE：安慰剂组 ===')
    gw = st.greenwood(g0.t, g0.d)
    for p in (25, 50, 75):
        print(p, percentile(gw, p))
    t50 = percentile(gw, 50)
    u = gw[gw.S > 0.55].t.max(); l = gw[gw.S <= 0.45].t.min()
    Su = gw.loc[gw.t == u, 'S'].item(); Sl = gw.loc[gw.t == l, 'S'].item()
    f = (Su - Sl) / (l - u)
    se_S = np.sqrt(gw.loc[gw.t == t50, 'var'].item())
    se_med = se_S / f
    print(f'u(50)={u}, S={Su:.4f}; l(50)={l}, S={Sl:.4f}; f={f:.4f}; se S(t50)={se_S:.4f}; se median={se_med:.3f}; '
          f'CI=({t50 - 1.96 * se_med:.2f}, {t50 + 1.96 * se_med:.2f})')
    t25, t75 = percentile(gw, 25), percentile(gw, 75)
    print('SIQR =', (t75 - t25) / 2)
    gw1 = st.greenwood(g1.t, g1.d)
    print('治疗组 25 百分位:', percentile(gw1, 25), ' 中位数:', percentile(gw1, 50))

    print('\n=== (e) 分层 log-rank：remission 按 LWBC3 分层 ===')
    rem['lwbc3'] = np.select([rem.logwbc <= 2.30, rem.logwbc <= 3.00], [1, 2], 3)
    Us, Vs = [], []
    for s in (1, 2, 3):
        sub = rem[rem.lwbc3 == s]
        tab, groups = st.risk_table(sub.t, sub.d, sub.Rx)
        # 第 1 组 = 安慰剂（Rx=1），与原书 Stata 表一致取 Rx=1 的 O-E
        m1, n1 = tab['m1'].values, tab['n1'].values
        mf = sum(tab[f'm{k}'] for k in groups).values; nf = sum(tab[f'n{k}'] for k in groups).values
        e1 = n1 * mf / nf
        v = np.where(nf > 1, n1 * (nf - n1) * mf * (nf - mf) / (nf ** 2 * (nf - 1)), 0)
        U, V = (m1 - e1).sum(), v.sum()
        Us.append(U); Vs.append(V)
        print(f'层 {s}: n={len(sub)}, O={m1.sum()}, E={e1.sum():.4f}, U={U:.4f}, V={V:.4f}, W={U * U / V:.3f}')
    print(f'合计 U={sum(Us):.4f}, V={sum(Vs):.4f}, W_S={sum(Us) ** 2 / sum(Vs):.3f}')
    chi, _, O, E = st.weighted_logrank(rem.t, rem.d, rem.Rx)
    print('不分层 W_L =', round(chi, 3))

    print('\n=== (f) log-rank 趋势检验：vets 三个表现状态组 ===')
    v = st.vets()
    v['ps3'] = np.select([v.karno <= 59, v.karno <= 74], [1, 2], 3)
    chi, df_, O, E = st.weighted_logrank(v.time, v.status, v.ps3)
    print('普通 log-rank chi2 =', round(chi, 3), 'df', df_, ' O =', O, ' E =', E.round(4))
    w = np.array([-1, 0, 1.0])
    UT = (w * (O - E)).sum()
    wbar = (w * E).sum() / E.sum()
    VT = ((w - wbar) ** 2 * E).sum()
    print(f'U_T={UT:.4f}, wbar={wbar:.4f}, V_T={VT:.4f}, W_T={UT ** 2 / VT:.3f}')
    # 精确方差：w' V w（V 为完整的超几何方差矩阵）
    tab, groups = st.risk_table(v.time, v.status, v.ps3)
    m = np.array([tab[f'm{k}'] for k in groups]).T; n = np.array([tab[f'n{k}'] for k in groups]).T
    mf, nf = m.sum(1), n.sum(1)
    Vfull = np.zeros((3, 3))
    for f_ in range(len(tab)):
        if nf[f_] < 2:
            continue
        c = mf[f_] * (nf[f_] - mf[f_]) / (nf[f_] ** 2 * (nf[f_] - 1))
        Vfull += c * (np.diag(n[f_] * nf[f_]) - np.outer(n[f_], n[f_]))
    print(f'精确方差 w\'Vw = {w @ Vfull @ w:.4f}, 精确趋势统计量 = {UT ** 2 / (w @ Vfull @ w):.3f}')
    from scipy import stats
    print('P 值：', stats.chi2.sf(UT ** 2 / VT, 1), stats.chi2.sf(UT ** 2 / (w @ Vfull @ w), 1))

    # ---------------- 图 ----------------
    # 图 1：寿命表估计 vs KM（两组）
    fig, ax = plt.subplots(figsize=(4.6, 2.7))
    for g, col, nm, cuts in [(g1, TRT, '治疗', [0, 5, 10, 15, 20, 25, 30, 40]), (g0, PLA, '安慰剂', [0, 5, 10, 15, 20, 25])]:
        x, y = st.km_step(g.t, g.d)
        ax.step(x, y, where='post', color=col, lw=1.3, label=f'{nm}：KM')
        ltx = life_table(g.t, g.d, cuts)
        S = np.r_[1, np.cumprod(ltx.p.values)]
        ax.plot(cuts[:len(S)], S, color=col, lw=1.1, ls=(0, (3, 2)), marker='o', ms=3.2, alpha=0.85,
                label=f'{nm}：寿命表（区间端点）')
    ax.set_xlim(0, 36); ax.set_ylim(0, 1.03)
    ax.set_xlabel('t（周）'); ax.set_ylabel('估计的生存函数')
    ax.legend(fontsize=6.5, loc='upper right')
    sp.save(fig, FIG / 'x2_lifetable')

    # 图 2：Nelson-Aalen 累积风险
    fig, ax = plt.subplots(figsize=(4.2, 2.7))
    for tab, col, nm, tmax in [(na1, TRT, '治疗', 35), (na0, PLA, '安慰剂', 23)]:
        xs = np.r_[0, tab.t.values, tmax]; ys = np.r_[0, tab.H_NA.values, tab.H_NA.values[-1]]
        ax.step(xs, ys, where='post', color=col, lw=1.4, label=nm)
    ax.set_xlabel('t（周）'); ax.set_ylabel(r'$\tilde H(t)=\sum d_j/n_j$')
    ax.set_xlim(0, 36); ax.set_ylim(0, None)
    ax.legend(fontsize=7, loc='upper left')
    sp.save(fig, FIG / 'x2_nelson_aalen')

    # 图 3：vets 全体：Nelson-Aalen 累积风险 + 不同带宽的核平滑风险
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(6.2, 2.5))
    tab = st.km(v.time, v.status)
    H = np.cumsum(tab.m / tab.n)
    a1.step(np.r_[0, tab.t], np.r_[0, H], where='post', color=sp.FOCAL, lw=1.3)
    a1.set_xlabel('t（天）'); a1.set_ylabel(r'$\tilde H(t)$')
    a1.set_title('(a) Nelson–Aalen 累积风险', fontsize=8)
    a1.set_xlim(0, 600); a1.set_ylim(0, 4)
    cols = sp.ordinal(3, light=0.75, dark=0.1)
    for b, col in zip((20, 50, 100), cols):
        grid = np.linspace(b, 500, 300)
        a2.plot(grid, kernel_hazard(v.time, v.status, grid, b), color=col, lw=1.4, label=f'b = {b}')
    a2.set_xlabel('t（天）'); a2.set_ylabel(r'$\tilde h(t)$（每天）')
    a2.set_title('(b) 核平滑的风险估计', fontsize=8)
    a2.set_ylim(0, None); a2.set_xlim(0, 520)
    a2.legend(fontsize=7, title='带宽', title_fontsize=7)
    fig.tight_layout()
    sp.save(fig, FIG / 'x2_kernel_hazard')
    for b in (20, 50, 100):
        print('b =', b, 'h at 50, 100, 200, 400:', kernel_hazard(v.time, v.status, [max(b, 50), 100, 200, 400], b).round(5))

if __name__ == '__main__':
    main()


def loglog_ci():
    """KM 的 log-log 变换置信区间（Collett 2.2.3）：S^{exp(±z se)}, se = sqrt(sum d/(n(n-d))) / |log S|。"""
    rem = st.remission()
    g1 = rem[rem.rx == 1]
    gw = st.greenwood(g1.t, g1.d)
    se = np.sqrt(gw.cum) / np.abs(np.log(gw.S))
    gw['ll_lo'] = gw.S ** np.exp(1.96 * se)
    gw['ll_hi'] = gw.S ** np.exp(-1.96 * se)
    print(gw[['t', 'n', 'm', 'S', 'cum', 'lo', 'hi', 'll_lo', 'll_hi']].round(4).to_string(index=False))


if __name__ == '__main__' and len(sys.argv) > 1 and sys.argv[1] == 'loglog':
    loglog_ci()
