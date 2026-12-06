"""第 7 章延伸（取材自 Collett 第 5–7 章）的补充图与 Gompertz 模型的极大似然拟合。
先运行 Rscript code/collett_ch7.R 生成 code/data/x7_*.csv。运行：python3 code/collett_ch7_figs.py"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import optimize, stats

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
sys.path.insert(0, str(ROOT / 'code'))
import sci_palette as sp  # noqa: E402
import survtools as st  # noqa: E402

sp.apply(font_size=8)
FIG = ROOT / 'figures'
D = ROOT / 'code' / 'data'
TRT, PLA = sp.BLUE, sp.VERMILLION


def linearize():
    rem = st.remission()
    fig, axes = plt.subplots(1, 3, figsize=(6.8, 2.5))
    for rx, col, nm in [(1, TRT, '治疗'), (0, PLA, '安慰剂')]:
        tab = st.km(rem.t[rem.rx == rx], rem.d[rem.rx == rx])
        tab = tab[(tab.S > 0) & (tab.S < 1)]
        lt = np.log(tab.t)
        ys = [np.log(-np.log(tab.S)), np.log(tab.S / (1 - tab.S)), stats.norm.ppf(1 - tab.S)]
        for ax, y in zip(axes, ys):
            ax.plot(lt, y, 'o-', ms=3, lw=0.9, color=col, label=nm)
            b = np.polyfit(lt, y, 1)
            ax.plot(lt, np.polyval(b, lt), color=col, lw=0.6, ls=':')
    titles = [r'(a) Weibull：$\ln\{-\ln\hat S\}$', r'(b) log-logistic：$\ln\{\hat S/(1-\hat S)\}$', r'(c) 对数正态：$\Phi^{-1}(1-\hat S)$']
    for ax, ttl in zip(axes, titles):
        ax.set_xlabel(r'$\ln t$'); ax.set_title(ttl, fontsize=7.5)
    axes[0].legend(fontsize=6.5, loc='upper left')
    fig.tight_layout()
    sp.save(fig, FIG / 'x7_linearize')


def qq():
    rem = st.remission()
    def pct(rx, p):
        tab = st.km(rem.t[rem.rx == rx], rem.d[rem.rx == rx])
        hit = tab[tab.S < 1 - p / 100]
        return float(hit.t.iloc[0]) if len(hit) else np.nan
    ps = [10, 20, 30, 40, 50]
    x = np.array([pct(0, p) for p in ps]); y = np.array([pct(1, p) for p in ps])
    slope = (x * y).sum() / (x * x).sum()
    print('Q-Q pairs (placebo, treat):', list(zip(x, y)), 'slope through origin:', round(slope, 3))
    fig, ax = plt.subplots(figsize=(3.6, 2.8))
    xx = np.linspace(0, 9, 10)
    ax.plot(xx, slope * xx, color=sp.CONTEXT, lw=1, ls='--', label=f'过原点的直线，斜率 {slope:.2f}')
    ax.plot(x, y, 'o', color=sp.FOCAL, ms=4)
    for xi, yi, p in zip(x, y, ps):
        ax.annotate(f'{p}%', (xi, yi), textcoords='offset points', xytext=(5, -3), fontsize=6.5, color=sp.INK2)
    ax.set_xlabel('安慰剂组的百分位数（周）'); ax.set_ylabel('治疗组的百分位数（周）')
    ax.set_xlim(0, 9.5); ax.set_ylim(0, 30)
    ax.legend(fontsize=6.5, loc='upper left')
    sp.save(fig, FIG / 'x7_qq')


def ph_vs_aft():
    t = np.linspace(0, 2.5, 501)
    h0 = np.where(t <= 1, 0.5, 1.0)
    H0 = lambda u: np.where(u <= 1, 0.5 * u, 0.5 + (u - 1))
    hP = 2 * h0
    hA = 2 * np.where(2 * t <= 1, 0.5, 1.0)
    S0, SP, SA = np.exp(-H0(t)), np.exp(-2 * H0(t)), np.exp(-H0(2 * t))
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(6.2, 2.5))
    for ax, ys, lab in [(a1, (h0, hP, hA), '风险函数'), (a2, (S0, SP, SA), '生存函数')]:
        ax.plot(t, ys[0], color=sp.INK, lw=1.4, label='第 I 组（基线）')
        ax.plot(t, ys[1], color=sp.FOCAL, lw=1.4, label='第 II 组：PH（$\\psi=2$）')
        ax.plot(t, ys[2], color=sp.VERMILLION, lw=1.4, ls='--', label='第 II 组：AFT（加速因子 2）')
        ax.set_xlabel('t（月）'); ax.set_ylabel(lab)
    a1.set_ylim(0, 2.3); a2.set_ylim(0, 1.02)
    for m, c in [(1.19, sp.INK), (0.69, sp.FOCAL), (0.60, sp.VERMILLION)]:
        a2.plot([m, m], [0, 0.5], color=c, lw=0.6, ls=':')
    a2.axhline(0.5, color=sp.CONTEXT, lw=0.5)
    a1.legend(fontsize=6.3, loc='lower right')
    fig.tight_layout()
    sp.save(fig, FIG / 'x7_ph_aft')


def ovarian_fit():
    cs = pd.read_csv(D / 'x7_ovarian_coxsnell.csv'); cs = cs[np.isfinite(cs.H)]
    fitted = pd.read_csv(D / 'x7_ovarian_fitted.csv')
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(6.4, 2.6))
    a1.plot([0, 1.6], [0, 1.6], color=sp.CONTEXT, lw=1, ls='--')
    a1.plot(cs.r, cs.H, 'o', ms=3.2, color=sp.FOCAL)
    a1.set_xlabel('Cox–Snell 残差'); a1.set_ylabel('残差的累积风险'); a1.set_title('(a) Weibull 模型的 Cox–Snell 残差', fontsize=8)
    cols = sp.ordinal(3, light=0.7, dark=0.1)
    names = ['低风险', '中风险', '高风险']
    for g in (1, 2, 3):
        km = pd.read_csv(D / f'x7_ovarian_km{g}.csv')
        a2.step(np.r_[km.t, 1230], np.r_[km.S, km.S.iloc[-1]], where='post', color=cols[g - 1], lw=1.1)
        a2.plot(fitted.t, fitted[f'g{g}'], color=cols[g - 1], lw=1.4, ls='--', label=names[g - 1])
    a2.set_xlabel('t（天）'); a2.set_ylabel('生存函数'); a2.set_ylim(0, 1.03)
    a2.set_title('(b) 观察（阶梯）与拟合（虚线）', fontsize=8)
    a2.legend(fontsize=6.5, loc='lower left')
    fig.tight_layout()
    sp.save(fig, FIG / 'x7_ovarian_fit')


def gompertz():
    """Gompertz PH：h = lambda exp(theta t) exp(b1 Age + b2 Treat)。用 R ovarian 导出的数据。"""
    o = pd.read_csv(D / 'x7_ovarian_resid.csv')
    t = o.time.values.astype(float); d = o.status.values; X = o[['Age', 'Treat']].values.astype(float)

    def nll(par, Xm):
        loglam, theta = par[0], par[1]
        b = np.array(par[2:]) if Xm is not None else np.array([])
        eta = loglam + (Xm @ b if Xm is not None else 0.0)
        H = np.exp(eta) * (np.expm1(theta * t) / theta if abs(theta) > 1e-12 else t)
        logh = eta + theta * t
        return -(np.sum(d * logh) - np.sum(H))

    fits = {}
    for nm, Xm, p0 in [('Age+Treat', X, [-13, 0.001, 0.1, -0.8]), ('Age', X[:, :1], [-13, 0.001, 0.1])]:
        best = None
        for start in ([*p0], [p0[0] + 1, 0.0005, *p0[2:]]):
            r = optimize.minimize(nll, start, args=(Xm,), method='Nelder-Mead', options={'maxiter': 40000, 'xatol': 1e-10, 'fatol': 1e-10})
            if best is None or r.fun < best.fun:
                best = r
        fits[nm] = best
        print(nm, 'lambda=%.4g theta=%.5f betas=%s  -2logL=%.3f' % (np.exp(best.x[0]), best.x[1], np.round(best.x[2:], 3), 2 * best.fun))
    print('LR for Treat (Gompertz):', round(2 * (fits['Age'].fun - fits['Age+Treat'].fun), 3), ' HR single vs combined:', round(np.exp(-fits['Age+Treat'].x[3]), 3))


if __name__ == '__main__':
    linearize(); qq(); ph_vs_aft(); ovarian_fit(); gompertz()


def interval_censored():
    """区间删失：Collett（Farrington 1996）的阶梯基线 PH 模型，用极大似然直接拟合；并画 Turnbull 与 Weibull 曲线。"""
    br = pd.read_csv(D / 'breast_retraction.csv')
    a = br.left.values.astype(float)
    b = br.right.values.astype(float)            # NaN = 右删失
    x = br.treat.values.astype(float)
    steps = np.array([4, 8, 12, 17, 23, 30, 34, 39, 48.0])  # Collett 的最小时间子集

    def S(t, logth, beta):
        th = np.exp(logth)
        cum = np.array([th[steps <= ti].sum() if np.isfinite(ti) else np.inf for ti in t])
        return np.exp(-np.exp(beta * x) * cum)

    def nll(par, with_beta):
        logth = par[:9]; beta = par[9] if with_beta else 0.0
        Sa = S(a, logth, beta)
        Sb = np.where(np.isnan(b), 0.0, S(np.nan_to_num(b, nan=1e9), logth, beta))
        p = np.clip(Sa - Sb, 1e-300, None)
        return -np.sum(np.log(p))

    r0 = optimize.minimize(nll, np.full(9, -2.5), args=(False,), method='BFGS')
    r1 = optimize.minimize(nll, np.r_[r0.x, 0.5], args=(True,), method='BFGS')
    se = np.sqrt(np.diag(r1.hess_inv))[9]
    th = np.exp(r1.x[:9]); beta = r1.x[9]
    S0 = np.exp(-np.cumsum(th)); S1 = S0 ** np.exp(beta)
    print('Farrington step model: -2logL null=%.3f, +treat=%.3f; beta=%.4f (se %.4f), HR=%.3f' % (2 * r0.fun, 2 * r1.fun, beta, se, np.exp(beta)))
    print('theta:', np.round(th, 4)); print('S0:', np.round(S0, 3)); print('S1:', np.round(S1, 3))

    fig, ax = plt.subplots(figsize=(4.8, 2.9))
    w = pd.read_csv(D / 'x7_ic_weibull.csv')
    for g, col, nm in [(0, TRT, '单纯放疗'), (1, PLA, '放疗加化疗')]:
        tb = pd.read_csv(D / f'x7_turnbull_{g}.csv')
        ax.step(np.r_[0, tb.t], np.r_[1, tb.S], where='post', color=col, lw=1.2, label=f'{nm}：Turnbull')
        ax.plot(w.t, w[f'S{g}'], color=col, lw=1.2, ls='--', label=f'{nm}：Weibull')
        ax.step(np.r_[0, steps], np.r_[1, S0 if g == 0 else S1], where='post', color=col, lw=0.8, ls=':', alpha=0.9)
    ax.set_xlim(0, 60); ax.set_ylim(0, 1.02)
    ax.set_xlabel('t（月）'); ax.set_ylabel('未发生回缩的概率')
    ax.legend(fontsize=6.3, loc='lower left')
    sp.save(fig, FIG / 'x7_interval_censored')


if __name__ == '__main__' and len(sys.argv) > 1 and sys.argv[1] == 'ic':
    interval_censored()
