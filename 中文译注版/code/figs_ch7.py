"""第 7 章重绘与补充图。运行：python3 code/figs_ch7.py

参数估计值均来自 code/ch7_check.R（survreg）与 code/ch7_frailty.py 的复算，与书中输出一致。
"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
sys.path.insert(0, str(ROOT / 'code'))
import sci_palette as sp  # noqa: E402
import survtools as st  # noqa: E402
import ch7_frailty as cf  # noqa: E402

sp.apply(font_size=8)
FIG = ROOT / 'figures'
COL = {0: sp.VERMILLION, 1: sp.BLUE}          # 安慰剂（TRT=0）/ 治疗（TRT=1），与前几章一致
A0_W, A1_W, P_W = 2.248, 1.267, 1 / 0.7322    # Weibull AFT
A0_E, A1_E = 2.159, 1.527                     # 指数 AFT


def _km_xy(t, d):
    tab = st.km(t, d)
    return tab['t'].values, tab['S'].values


def km_vs_param():
    """缓解数据：KM 阶梯估计与拟合的 Weibull、指数生存曲线。"""
    df = st.remission()
    fig, ax = plt.subplots(figsize=(4.6, 3.0))
    tt = np.linspace(0.01, 36, 400)
    for g, nm in [(0, '安慰剂 TRT=0'), (1, '治疗 TRT=1')]:
        s = df[df.rx == g]
        x, y = st.km_step(s.t, s.d, tmax=s.t.max())
        ax.step(x, y, where='post', color=COL[g], lw=1.0, alpha=0.75, label=f'{nm}：KM')
        ax.plot(tt, np.exp(-(tt / np.exp(A0_W + A1_W * g)) ** P_W), color=COL[g], lw=1.6, label=f'{nm}：Weibull 拟合')
        ax.plot(tt, np.exp(-tt / np.exp(A0_E + A1_E * g)), color=COL[g], lw=1.0, ls='--', label=f'{nm}：指数拟合')
    ax.set_xlabel('t（周）')
    ax.set_ylabel('S(t)')
    ax.set_xlim(0, 36)
    ax.set_ylim(0, 1.02)
    h, lab = ax.get_legend_handles_labels()
    order = [0, 3, 1, 4, 2, 5]
    fig.legend([h[i] for i in order], [lab[i] for i in order], fontsize=6.5, ncol=3, loc='lower center', frameon=False,
               bbox_to_anchor=(0.5, -0.01))
    fig.subplots_adjust(bottom=0.33)
    sp.save(fig, FIG / 'c7_km_vs_param')


def hazard_shapes():
    """Weibull 与 log-logistic 风险函数随形状参数 p 的变化（λ=1）。"""
    t = np.linspace(0.005, 3, 400)
    fig, axes = plt.subplots(1, 2, figsize=(6.4, 2.3))
    ps = [0.5, 1, 1.5, 3]
    cols = sp.ordinal(len(ps))
    for p, c in zip(ps, cols):
        axes[0].plot(t, p * t ** (p - 1), color=c, lw=1.5, label=f'p = {p}')
    axes[0].set_ylim(0, 4)
    axes[0].set_title(r'(a) Weibull：$h(t)=\lambda p t^{p-1}$', fontsize=8)
    ps2 = [0.8, 1, 2, 4]
    for p, c in zip(ps2, cols):
        axes[1].plot(t, p * t ** (p - 1) / (1 + t ** p), color=c, lw=1.5, label=f'p = {p}')
    axes[1].set_ylim(0, 2.2)
    axes[1].set_title(r'(b) log-logistic：$h(t)=\dfrac{\lambda p t^{p-1}}{1+\lambda t^{p}}$', fontsize=8)
    for ax in axes:
        ax.set_xlabel('t')
        ax.set_ylabel('h(t)')
        ax.legend(fontsize=6.8, frameon=False)
    fig.tight_layout()
    sp.save(fig, FIG / 'c7_hazard_shapes')


def aft_quantiles():
    """指数 AFT 模型：两组生存曲线在每个分位数处的时间之比都是 γ = e^{1.527} = 4.60。"""
    fig, ax = plt.subplots(figsize=(4.6, 2.5))
    tt = np.linspace(0, 70, 500)
    sc = {g: np.exp(A0_E + A1_E * g) for g in (0, 1)}
    for g, nm in [(0, '安慰剂 TRT=0'), (1, '治疗 TRT=1')]:
        ax.plot(tt, np.exp(-tt / sc[g]), color=COL[g], lw=1.6, label=nm)
    for q in (0.75, 0.5, 0.25):
        t0, t1 = -np.log(q) * sc[0], -np.log(q) * sc[1]
        ax.plot([0, t1], [q, q], color=sp.CONTEXT, lw=0.7, ls=':')
        ax.plot([t0, t0], [0, q], color=COL[0], lw=0.6, ls=':')
        ax.plot([t1, t1], [0, q], color=COL[1], lw=0.6, ls=':')
        ax.annotate('', xy=(t1, q), xytext=(t0, q), arrowprops=dict(arrowstyle='->', color=sp.INK2, lw=0.8))
        ax.text(t1 + 1.2, q + 0.012, f'{t1:.1f} / {t0:.1f} = {t1 / t0:.2f}', fontsize=6.8, color=sp.INK2, va='bottom')
    ax.set_xlabel('t（周）')
    ax.set_ylabel('S(t)')
    ax.set_xlim(0, 70)
    ax.set_ylim(0, 1.02)
    ax.legend(fontsize=7, frameon=False, loc='upper right')
    sp.save(fig, FIG / 'c7_aft_quantiles')


def weibull_loglog():
    """ln[-ln Ŝ(t)] 对 ln t：两组 KM 点与拟合的 Weibull PH 直线（公共斜率 p = 1.366）。"""
    df = st.remission()
    b0, b1 = -A0_W * P_W, -A1_W * P_W
    fig, ax = plt.subplots(figsize=(3.6, 2.6))
    lt = np.linspace(0, 3.6, 50)
    for g, nm, mk in [(0, '安慰剂 TRT=0', 'o'), (1, '治疗 TRT=1', '^')]:
        s = df[df.rx == g]
        x, y = _km_xy(s.t, s.d)
        k = y > 0
        ax.plot(np.log(x[k]), np.log(-np.log(y[k])), mk, color=COL[g], ms=4, mfc='none', label=f'{nm}（KM）')
        ax.plot(lt, b0 + b1 * g + P_W * lt, color=COL[g], lw=1.2)
    ax.text(0.15, 0.95, f'拟合直线：斜率 p = {P_W:.3f}\n两线间距 = $\\hat\\beta_1$ = {b1:.3f}', fontsize=6.8, color=sp.INK2, va='top',
            transform=ax.transAxes)
    ax.set_xlabel('ln t')
    ax.set_ylabel(r'$\ln[-\ln \hat S(t)]$')
    ax.legend(fontsize=6.5, frameon=False, loc='lower right')
    sp.save(fig, FIG / 'c7_weibull_loglog')


def loglogistic_odds():
    """ln[Ŝ/(1-Ŝ)] 对 ln t：WBCCAT 中（1）/ 高（2）两组与拟合的 log-logistic AFT 直线。"""
    df = st.remission()
    df = df[df.logwbc > 2.3].copy()
    df['w'] = np.where(df.logwbc > 3.0, 2, 1)
    a0, a1, p = 3.495, -0.871, 1 / 0.459
    fig, ax = plt.subplots(figsize=(3.6, 2.6))
    lt = np.linspace(0.5, 3.6, 50)
    cols = {1: sp.GREEN, 2: sp.PURPLE}
    for w, nm, mk in [(1, '中 WBCCAT=1', 'o'), (2, '高 WBCCAT=2', '^')]:
        s = df[df.w == w]
        x, y = _km_xy(s.t, s.d)
        k = (y > 0) & (y < 1)
        ax.plot(np.log(x[k]), np.log(y[k] / (1 - y[k])), mk, color=cols[w], ms=4, mfc='none', label=f'{nm}（KM，n={len(s)}）')
        ax.plot(lt, p * (a0 + a1 * w) - p * lt, color=cols[w], lw=1.2)
    ax.text(0.97, 0.95, f'拟合直线：斜率 -p = -{p:.2f}', fontsize=6.8, color=sp.INK2, ha='right', va='top', transform=ax.transAxes)
    ax.set_xlabel('ln t')
    ax.set_ylabel(r'$\ln[\hat S(t)/(1-\hat S(t))]$')
    ax.legend(fontsize=6.3, frameon=False, loc='lower left')
    sp.save(fig, FIG / 'c7_loglogistic_odds')


def frailty():
    """Model 2（Weibull + gamma 脆弱项）：个体风险、总体（无条件）风险与总体 HR。"""
    r = cf.fit(True)
    b, p, th = r.x[:6], np.exp(r.x[6]), np.exp(r.x[7])
    v = cf.v
    xm = np.array([1, 1, v.karno.mean(), v.diagtime.mean(), v.age.mean(), v.prior.mean()])
    t = np.linspace(0.5, 600, 800)

    def parts(tx):
        x = xm.copy()
        x[1] = tx
        lam = np.exp(x @ b)
        H = lam * t ** p
        h = lam * p * t ** (p - 1)
        return h, H

    h1, H1 = parts(1)
    h2, H2 = parts(2)
    hu1 = h1 / (1 + th * H1)
    hu2 = h2 / (1 + th * H2)
    fig, axes = plt.subplots(1, 2, figsize=(6.6, 2.5))
    ax = axes[0]
    for a, ls in [(0.3, ':'), (1, '-'), (2, '--')]:
        ax.plot(t, a * h1, color=sp.CONTEXT if a != 1 else sp.INK2, lw=0.9, ls=ls, label=fr'个体风险 $\alpha h(t)$，$\alpha$={a}')
    ax.plot(t, hu1, color=sp.BLUE, lw=1.8, label=r'总体（无条件）风险 $h_U(t)$')
    ax.set_ylim(0, 0.045)
    ax.set_xlabel('t（天）')
    ax.set_ylabel('风险')
    ax.set_title(f'(a) 标准治疗 TX=1：p = {p:.2f}，θ = {th:.3f}', fontsize=8)
    ax.legend(fontsize=6.3, frameon=False, loc='upper right')
    ax = axes[1]
    ax.plot(t, hu2 / hu1, color=sp.BLUE, lw=1.8, label='总体 HR：$h_{U2}(t)/h_{U1}(t)$')
    ax.axhline(np.exp(b[1]), color=sp.INK2, lw=1, ls='--', label=fr'个体 HR：$e^{{\hat\beta_1}}$ = {np.exp(b[1]):.2f}')
    ax.axhline(1, color=sp.CONTEXT, lw=0.7, ls=':')
    ax.set_ylim(0.95, 1.14)
    ax.set_xlabel('t（天）')
    ax.set_ylabel('HR（TX=2 vs TX=1）')
    ax.set_title('(b) 总体水平上 PH 不再成立', fontsize=8)
    ax.legend(fontsize=6.5, frameon=False, loc='lower left')
    fig.tight_layout()
    sp.save(fig, FIG / 'c7_frailty')
    print('peak of hU1 at t =', round(float(t[np.argmax(hu1)]), 1))


if __name__ == '__main__':
    km_vs_param()
    hazard_shapes()
    aft_quantiles()
    weibull_loglog()
    loglogistic_odds()
    frailty()
    print('ok')
