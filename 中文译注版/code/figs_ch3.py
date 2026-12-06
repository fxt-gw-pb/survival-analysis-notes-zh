"""第 3 章重绘与补充图。运行：python3 code/figs_ch3.py"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy import optimize

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
sys.path.insert(0, str(ROOT / 'code'))
import sci_palette as sp  # noqa: E402
import survtools as st  # noqa: E402

sp.apply(font_size=8)
FIG = ROOT / 'figures'
TRT, PLA = sp.BLUE, sp.VERMILLION


def fit(cols):
    df = st.remission()
    X = df[cols].values.astype(float)
    f = lambda b: -st.cox_breslow(df.t, df.d, X, b)[0]
    res = optimize.minimize(f, np.zeros(len(cols)), method='BFGS')
    return res.x, -res.fun, df


def partial_lik_curve():
    """模型 1 的对数偏似然曲线：MLE、LR 与 Wald 的几何意义。"""
    b_hat, ll_hat, df = fit(['Rx'])
    bs = np.linspace(-0.3, 3.2, 300)
    ll = np.array([st.cox_breslow(df.t, df.d, df[['Rx']].values, [b])[0] for b in bs])
    ll0 = st.cox_breslow(df.t, df.d, df[['Rx']].values, [0.0])[0]
    fig, ax = plt.subplots(figsize=(4.8, 2.6))
    ax.plot(bs, ll, color=sp.INK, lw=1.4)
    ax.plot(b_hat[0], ll_hat, 'o', color=PLA, ms=5)
    ax.plot(0, ll0, 'o', color=sp.CONTEXT, ms=5)
    ax.annotate(rf'MLE $\hat\beta_1={b_hat[0]:.3f}$' + '\n' + rf'$\ln L={ll_hat:.3f}$', xy=(b_hat[0], ll_hat),
                xytext=(b_hat[0] + 0.25, ll_hat - 4.5), fontsize=7, color=PLA,
                arrowprops=dict(arrowstyle='->', color=PLA, lw=0.7))
    ax.annotate(rf'$\beta_1=0$（$H_0$）' + '\n' + rf'$\ln L={ll0:.3f}$', xy=(0, ll0), xytext=(0.45, ll0 - 1.6),
                fontsize=7, color=sp.INK2, arrowprops=dict(arrowstyle='->', color=sp.INK2, lw=0.7))
    ax.annotate('', xy=(-0.18, ll_hat), xytext=(-0.18, ll0),
                arrowprops=dict(arrowstyle='<->', color=sp.BLUE, lw=1))
    ax.text(-0.13, (ll_hat + ll0) / 2, f'LR = 2×{ll_hat - ll0:.2f}\n= {2 * (ll_hat - ll0):.2f}',
            fontsize=7, color=sp.BLUE, va='center')
    ax.axhline(ll_hat, color=sp.GRID, lw=0.8)
    ax.set_xlabel(r'$\beta_1$（Rx 的系数）')
    ax.set_ylabel(r'对数偏似然 $\ln L(\beta_1)$')
    ax.set_xlim(-0.3, 3.2)
    sp.save(fig, FIG / 'c3_partial_lik')
    return b_hat, ll_hat, ll0


def adjusted_curves():
    """模型 2 的调整生存曲线（log WBC 取均值 2.93），并与 KM 曲线对照。"""
    b, ll, df = fit(['Rx', 'logwbc'])
    _, times, H0 = st.cox_breslow(df.t, df.d, df[['Rx', 'logwbc']].values, b)
    xbar = df.logwbc.mean()
    fig, axes = plt.subplots(1, 2, figsize=(6.4, 2.6), sharey=True)
    for rx, col, nm in [(0, TRT, '治疗（Rx＝0）'), (1, PLA, '安慰剂（Rx＝1）')]:
        expo = np.exp(b[0] * rx + b[1] * xbar)
        S = np.exp(-H0 * expo)
        x = np.r_[0, times, 35]
        y = np.r_[1, S, S[-1]]
        axes[0].step(x, y, where='post', color=col, lw=1.6, label=nm + rf'：$[\hat S_0(t)]^{{{expo:.1f}}}$')
        g = df[df.Rx == rx]
        kx, ky = st.km_step(g.t, g.d)
        axes[1].step(x, y, where='post', color=col, lw=1.6, label=f'Cox 调整：{nm}')
        axes[1].step(kx, ky, where='post', color=col, lw=1.0, ls=':', label=f'KM（未调整）：{nm}')
    axes[0].set_title('(a) 调整 log WBC＝2.93 的生存曲线', fontsize=8)
    axes[1].set_title('(b) 与 KM 曲线对照', fontsize=8)
    for ax in axes:
        ax.set_xlim(0, 35)
        ax.set_ylim(0, 1.03)
        ax.set_xlabel('t（周）')
    axes[0].set_ylabel(r'$\hat S(t,\mathbf{X})$')
    axes[0].legend(fontsize=6.8, loc='upper right')
    axes[1].legend(fontsize=6.2, loc='upper right')
    fig.tight_layout()
    sp.save(fig, FIG / 'c3_adjusted_curves')
    return b, xbar


def interaction_hr():
    """模型 3：HR(log WBC) = exp(β1 + β3 log WBC) 及逐点 95% CI。"""
    df = st.remission()
    df['RxW'] = df.Rx * df.logwbc
    X = df[['Rx', 'logwbc', 'RxW']].values
    f = lambda bb: -st.cox_breslow(df.t, df.d, X, bb)[0]
    res = optimize.minimize(f, np.zeros(3), method='BFGS')
    b3 = res.x
    # 观测信息矩阵（数值二阶导）
    eps = 1e-4
    Hm = np.zeros((3, 3))
    for i in range(3):
        for j in range(3):
            e_i = np.eye(3)[i] * eps
            e_j = np.eye(3)[j] * eps
            Hm[i, j] = (f(b3 + e_i + e_j) - f(b3 + e_i - e_j) - f(b3 - e_i + e_j) + f(b3 - e_i - e_j)) / (4 * eps ** 2)
    V = np.linalg.inv(Hm)
    w = np.linspace(1.4, 5.0, 200)
    l = b3[0] + b3[2] * w
    se = np.sqrt(V[0, 0] + w ** 2 * V[2, 2] + 2 * w * V[0, 2])
    fig, ax = plt.subplots(figsize=(4.8, 2.6))
    ax.fill_between(w, np.exp(l - 1.96 * se), np.exp(l + 1.96 * se), color=sp.BLUE, alpha=0.15, lw=0,
                    label='逐点 95% CI')
    ax.plot(w, np.exp(l), color=sp.BLUE, lw=1.6, label=r'$\widehat{HR}=\exp(2.355-0.342\,\log WBC)$')
    ax.axhline(1, color=sp.INK2, lw=0.8, ls='--')
    ax.axhline(np.exp(1.294), color=sp.VERMILLION, lw=1, ls=':', label='模型 2（无交互）：3.65')
    for wv in (2, 4):
        lv = b3[0] + b3[2] * wv
        sv = np.sqrt(V[0, 0] + wv ** 2 * V[2, 2] + 2 * wv * V[0, 2])
        ax.errorbar(wv, np.exp(lv), yerr=[[np.exp(lv) - np.exp(lv - 1.96 * sv)], [np.exp(lv + 1.96 * sv) - np.exp(lv)]],
                    fmt='o', color=sp.INK, ms=4, capsize=3, lw=1)
        ax.text(wv + 0.08, np.exp(lv) * 1.12, f'{np.exp(lv):.2f}', fontsize=7)
    ax.set_yscale('log')
    ax.set_yticks([0.5, 1, 2, 5, 10, 20, 50], ['0.5', '1', '2', '5', '10', '20', '50'])
    ax.set_xlabel('log WBC')
    ax.set_ylabel('安慰剂 vs 治疗的 HR（对数刻度）')
    ax.legend(fontsize=6.5, loc='upper right')
    sp.save(fig, FIG / 'c3_interaction_hr')
    return b3, V


def ph_meaning():
    """PH 假定：两条风险函数成比例（原尺度与对数尺度），以及对应的生存曲线 S1 = S0^HR。"""
    t = np.linspace(0.05, 30, 400)
    h0 = 0.02 + 0.03 * np.sin(t / 5) ** 2 + 0.002 * t  # 任意形状的基线风险（示意）
    HR = 3.65
    H0 = np.cumsum(h0) * (t[1] - t[0])
    fig, axes = plt.subplots(1, 3, figsize=(6.6, 2.3))
    axes[0].plot(t, h0, color=TRT, label='治疗：$h_0(t)$')
    axes[0].plot(t, HR * h0, color=PLA, label='安慰剂：$3.65\\,h_0(t)$')
    axes[0].set_title('(a) 风险函数', fontsize=8)
    axes[1].plot(t, np.log(h0), color=TRT)
    axes[1].plot(t, np.log(HR * h0), color=PLA)
    axes[1].annotate('', xy=(22, np.log(HR * h0[290])), xytext=(22, np.log(h0[290])),
                     arrowprops=dict(arrowstyle='<->', lw=0.8))
    axes[1].text(22.6, np.log(h0[290]) + 0.55, r'$\ln 3.65$' + '\n＝1.29\n处处相同', fontsize=6.5)
    axes[1].set_title('(b) 对数风险：平行线', fontsize=8)
    axes[2].plot(t, np.exp(-H0), color=TRT, label='$S_0(t)$')
    axes[2].plot(t, np.exp(-H0) ** HR, color=PLA, label='$[S_0(t)]^{3.65}$')
    axes[2].set_title('(c) 生存函数：不会交叉', fontsize=8)
    axes[2].set_ylim(0, 1.03)
    axes[0].legend(fontsize=6.5)
    axes[2].legend(fontsize=6.5)
    for ax in axes:
        ax.set_xlabel('t')
    fig.tight_layout()
    sp.save(fig, FIG / 'c3_ph_meaning')


def hazards_cross():
    """手术 vs 非手术：风险函数交叉 ⇒ HR 随时间变化（示意）。"""
    t = np.linspace(0.05, 10, 400)
    h_surg = 0.05 + 0.6 * np.exp(-t / 1.73)        # 手术：早期风险高，随后下降
    h_none = 0.12 + 0.012 * t                       # 非手术：平稳略升
    fig, axes = plt.subplots(1, 2, figsize=(6.4, 2.4))
    axes[0].plot(t, h_surg, color=sp.BLUE, label='E＝0（手术）')
    axes[0].plot(t, h_none, color=sp.VERMILLION, label='E＝1（非手术，仅放疗）')
    tc = t[np.argmin(np.abs(h_surg - h_none))]
    axes[0].axvline(tc, color=sp.CONTEXT, ls='--', lw=0.8)
    axes[0].text(tc + 0.15, 0.55, f'约 {tc:.0f} 天处交叉', fontsize=7, color=sp.INK2)
    axes[0].set_xlabel('t（天）')
    axes[0].set_ylabel('h(t)')
    axes[0].set_title('(a) 风险函数交叉（示意）', fontsize=8)
    axes[0].legend(fontsize=6.8)
    axes[1].plot(t, h_none / h_surg, color=sp.INK)
    axes[1].axhline(1, color=sp.INK2, ls='--', lw=0.8)
    axes[1].fill_between(t, h_none / h_surg, 1, where=t < tc, color=sp.BLUE, alpha=0.12, lw=0)
    axes[1].fill_between(t, h_none / h_surg, 1, where=t >= tc, color=sp.VERMILLION, alpha=0.12, lw=0)
    axes[1].text(2.4, 0.28, 'HR<1（早期）：非手术风险更低', fontsize=7, color=sp.BLUE)
    axes[1].text(4.6, 0.6, 'HR>1（后期）：手术更有利', fontsize=7, color=sp.VERMILLION)
    axes[1].set_yscale('log')
    axes[1].set_yticks([0.2, 0.5, 1, 2], ['0.2', '0.5', '1', '2'])
    axes[1].set_xlabel('t（天）')
    axes[1].set_ylabel('HR(t)＝h(E=1)/h(E=0)')
    axes[1].set_title('(b) HR 随时间变化：PH 不成立', fontsize=8)
    fig.tight_layout()
    sp.save(fig, FIG / 'c3_hazards_cross')


def age_scale():
    """H、I、J、K 四人：研究时间尺度（封闭队列）vs 年龄尺度（开放队列）。"""
    data = [('H', 2, 1, 65, 67), ('I', 6, 0, 65, 71), ('J', 6, 0, 74, 80), ('K', 3, 1, 75, 78)]
    fig, axes = plt.subplots(1, 2, figsize=(6.6, 2.3))
    for k, (nm, t, d, a0, a) in enumerate(data):
        y = 4 - k
        for ax, (s, e) in zip(axes, [(0, t), (a0, a)]):
            ax.plot([s, e], [y, y], color=PLA if d else TRT, lw=2)
            ax.plot(e, y, 'x' if d else 'o', color=PLA if d else TRT, ms=6 if d else 4, mfc='white' if not d else None)
            ax.text(s - 0.25 if ax is axes[0] else s - 0.5, y, nm, ha='right', va='center', fontsize=7.5)
    axes[0].axvline(2, color=sp.CONTEXT, ls=':', lw=0.8)
    axes[0].axvline(3, color=sp.CONTEXT, ls=':', lw=0.8)
    axes[0].text(2, 4.6, 'R(2)={H,I,J,K}', fontsize=6.5, ha='center')
    axes[0].text(3.3, 0.25, 'R(3)={I,J,K}', fontsize=6.5)
    axes[0].set_xlim(-1, 7)
    axes[0].set_xlabel('研究时间 t（自入组起）')
    axes[0].set_title('(a) 研究时间尺度：封闭队列', fontsize=8)
    axes[1].axvline(67, color=sp.CONTEXT, ls=':', lw=0.8)
    axes[1].axvline(78, color=sp.CONTEXT, ls=':', lw=0.8)
    axes[1].text(67, 4.6, 'R(67)={H,I}', fontsize=6.5, ha='center')
    axes[1].text(78, 4.6, 'R(78)={J,K}', fontsize=6.5, ha='center')
    axes[1].set_xlim(63, 82)
    axes[1].set_xlabel('年龄 a（自入组年龄 $a_0$ 起观察）')
    axes[1].set_title('(b) 年龄尺度（考虑左截断）：开放队列', fontsize=8)
    for ax in axes:
        ax.set_yticks([])
        ax.set_ylim(0, 5.1)
        ax.grid(axis='y', visible=False)
    fig.tight_layout()
    sp.save(fig, FIG / 'c3_age_scale')


if __name__ == '__main__':
    print('model1', partial_lik_curve())
    print('model2 adjusted', adjusted_curves())
    print('model3', interaction_hr()[0])
    ph_meaning()
    hazards_cross()
    age_scale()
