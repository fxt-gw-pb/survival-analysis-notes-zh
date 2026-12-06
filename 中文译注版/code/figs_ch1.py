"""第 1 章重绘与补充图。运行：python3 code/figs_ch1.py"""
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'scripts'))
sys.path.insert(0, str(ROOT / 'code'))
import sci_palette as sp  # noqa: E402
import survtools as st  # noqa: E402

sp.apply(font_size=8)
FIG = ROOT / 'figures'


def censor_timeline():
    """原书 p.6–7 的 A–F 六人随访图：(a) 日历时间；(b) 以入组为 0 点的研究时间。"""
    people = [  # 名, 入组周, 离开周, 是否事件, 离开原因
        ('A', 0, 5, 1, '事件'), ('B', 0, 12, 0, '研究结束'), ('C', 2.5, 6, 0, '退出'),
        ('D', 4, 12, 0, '研究结束'), ('E', 3, 9, 0, '失访'), ('F', 8, 11.5, 1, '事件')]
    fig, axes = plt.subplots(1, 2, figsize=(6.4, 2.5), sharey=True)
    for k, ax in enumerate(axes):
        for i, (nm, a, b, ev, why) in enumerate(people):
            y = len(people) - i
            s, e = (a, b) if k == 0 else (0, b - a)
            col = sp.VERMILLION if ev else sp.BLUE
            ax.plot([s, e], [y, y], color=col, lw=2, solid_capstyle='butt')
            ax.plot(s, y, 'o', ms=3, color=sp.INK2)
            if ev:
                ax.plot(e, y, 'x', ms=7, mew=2, color=sp.VERMILLION)
            else:
                ax.plot(e, y, '>', ms=5, color=sp.BLUE)
            lab = f'T={b - a:g}' + ('' if ev else '+')
            ax.text(e + 0.3, y, lab if k == 1 else why, va='center', fontsize=7, color=sp.INK2)
        if k == 0:
            ax.axvline(12, ls='--', color=sp.CONTEXT, lw=0.8)
            ax.text(12, 6.75, '研究结束', ha='center', fontsize=7, color=sp.INK2)
            ax.set_xlabel('日历时间（研究开始后的周数）')
            ax.set_title('(a) 按日历时间排列')
            ax.set_xlim(0, 15.5)
        else:
            ax.set_xlabel('研究时间（自各人入组起算的周数）')
            ax.set_title('(b) 分析视角：每人的时间起点都对齐到 0')
            ax.set_xlim(0, 15.5)
        ax.set_yticks(range(1, 7), [p[0] for p in people][::-1])
        ax.set_ylim(0.4, 7.0)
        ax.grid(axis='y', visible=False)
    axes[0].plot([], [], color=sp.VERMILLION, marker='x', lw=2, label='发生事件（失效）')
    axes[0].plot([], [], color=sp.BLUE, marker='>', lw=2, label='删失')
    fig.legend(loc='lower center', ncol=2, bbox_to_anchor=(0.5, -0.06))
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    sp.save(fig, FIG / 'c1_censor_timeline')


def hazard_shapes():
    """四类风险函数（上排）及其对应的生存函数（下排）。"""
    t = np.linspace(0.001, 10, 400)
    lam = 0.25
    cases = []
    # 1 常数风险（指数）
    cases.append(('① 常数风险\n（指数模型）', np.full_like(t, lam), np.exp(-lam * t)))
    # 2 递增 Weibull p=2
    p, l = 2.0, 0.2
    cases.append(('② 递增 Weibull\n（p=2）', l * p * (l * t) ** (p - 1), np.exp(-(l * t) ** p)))
    # 3 递减 Weibull p=0.5
    p, l = 0.5, 0.2
    cases.append(('③ 递减 Weibull\n（p=0.5）', l * p * (l * t) ** (p - 1), np.exp(-(l * t) ** p)))
    # 4 对数正态 先升后降
    dist = stats.lognorm(s=0.6, scale=np.exp(1.0))
    cases.append(('④ 对数正态\n（先升后降）', dist.pdf(t) / dist.sf(t), dist.sf(t)))
    fig, axes = plt.subplots(2, 4, figsize=(6.6, 3.2), sharex=True)
    for j, (title, h, s) in enumerate(cases):
        axes[0, j].plot(t, h, color=sp.VERMILLION)
        axes[0, j].set_title(title, fontsize=7.5)
        axes[0, j].set_ylim(0, 1.2 if j != 2 else 1.2)
        axes[1, j].plot(t, s, color=sp.BLUE)
        axes[1, j].set_ylim(0, 1.05)
        axes[1, j].set_xlabel('t')
    axes[0, 0].set_ylabel('风险函数 h(t)')
    axes[1, 0].set_ylabel('生存函数 S(t)')
    fig.tight_layout()
    sp.save(fig, FIG / 'c1_hazard_shapes')


def theory_vs_km():
    """模拟：理论生存曲线 vs 有限样本的 KM 阶梯估计（研究在第 20 周结束）。"""
    rng = np.random.default_rng(2026)
    n, end = 30, 20
    true = stats.weibull_min(c=1.5, scale=18)
    T = true.rvs(n, random_state=rng)
    obs = np.minimum(T, end)
    d = (T <= end).astype(int)
    x, y = st.km_step(obs, d, tmax=end)
    tt = np.linspace(0, 60, 400)
    fig, ax = plt.subplots(figsize=(4.6, 2.5))
    ax.plot(tt, true.sf(tt), color=sp.CONTEXT, lw=1.6, label='理论 S(t)：光滑、最终降到 0')
    ax.step(x, y, where='post', color=sp.BLUE, lw=1.6, label=r'估计 $\hat S(t)$：阶梯函数')
    ax.axvline(end, ls='--', color=sp.INK2, lw=0.8)
    ax.text(end + 0.6, 0.9, '研究结束\n（其后无数据）', fontsize=7, color=sp.INK2)
    ax.annotate(rf'$\hat S$ 停在 {y[-1]:.2f}，并未降到 0', xy=(end, y[-1]), xytext=(30, 0.42),
                fontsize=7, color=sp.BLUE, arrowprops=dict(arrowstyle='->', color=sp.BLUE, lw=0.7))
    ax.set_xlabel('t（周）')
    ax.set_ylabel('生存概率')
    ax.set_xlim(0, 60)
    ax.set_ylim(0, 1.05)
    ax.legend(loc='upper right', fontsize=7)
    sp.save(fig, FIG / 'c1_theory_vs_km')


def hazard_limit():
    """用 Weibull 例子演示：P(t≤T<t+Δt | T≥t)/Δt 随 Δt→0 收敛到 h(t)。"""
    dist = stats.weibull_min(c=2.0, scale=10)
    t = np.linspace(0.01, 20, 300)
    h = dist.pdf(t) / dist.sf(t)
    fig, ax = plt.subplots(figsize=(4.6, 2.5))
    ramp = sp.ordinal(3)
    for col, dt in zip(ramp, [5, 2, 0.5]):
        ratio = (dist.sf(t) - dist.sf(t + dt)) / dist.sf(t) / dt
        ax.plot(t, ratio, color=col, lw=1.3, label=fr'$\Delta t={dt}$ 时的 $P/\Delta t$')
    ax.plot(t, h, color=sp.INK, lw=1.1, ls='--', label=r'极限 $h(t)$')
    ax.set_xlabel('t')
    ax.set_ylabel('条件失效概率 / 区间长度')
    ax.legend(fontsize=7, loc='upper left')
    ax.set_xlim(0, 20)
    ax.set_ylim(0, 0.42)
    sp.save(fig, FIG / 'c1_hazard_limit')


def remission_km():
    """原书 p.29 图的重绘：缓解数据两组 KM 曲线与中位生存时间（按数据实算）。"""
    df = st.remission()
    fig, ax = plt.subplots(figsize=(4.6, 2.7))
    for rx, col, nm in [(1, sp.BLUE, '第 1 组（治疗）'), (0, sp.VERMILLION, '第 2 组（安慰剂）')]:
        g = df[df.rx == rx]
        x, y = st.km_step(g.t, g.d)
        ax.step(x, y, where='post', color=col, lw=1.6, label=nm)
        cens = g[g.d == 0]
        if len(cens):
            tab = st.km(g.t, g.d)
            sc = [tab.S[tab.t <= c].iloc[-1] if (tab.t <= c).any() else 1.0 for c in cens.t]
            ax.plot(cens.t, sc, '|', ms=7, mew=1.1, color=col)
        med = st.km_median(g.t, g.d)
        ax.plot([0, med], [0.5, 0.5], color=sp.CONTEXT, lw=0.7, ls=':')
        ax.plot([med, med], [0.5, 0], color=col, lw=0.8, ls=':')
        ax.text(med + 0.4, 0.04, f'中位数 = {med:g} 周', ha='left', fontsize=7, color=col)
    ax.set_xlabel('t（周）')
    ax.set_ylabel(r'$\hat S(t)$')
    ax.set_ylim(0, 1.04)
    ax.set_xlim(0, 36)
    ax.legend(fontsize=7, loc='upper right')
    sp.save(fig, FIG / 'c1_remission_km')


def logwbc_groups():
    """补充图：两组 log WBC 的实际分布（检查原书所说的“不平衡”）。"""
    df = st.remission()
    fig, ax = plt.subplots(figsize=(4.6, 1.9))
    rng = np.random.default_rng(1)
    for k, (rx, col, nm) in enumerate([(1, sp.BLUE, '治疗组'), (0, sp.VERMILLION, '安慰剂组')]):
        v = df[df.rx == rx].logwbc.values
        y = np.full_like(v, 1 - k) + rng.uniform(-0.12, 0.12, len(v))
        ax.plot(v, y, 'o', ms=4, color=col, alpha=0.85)
        ax.plot([v.mean()] * 2, [1 - k - 0.3, 1 - k + 0.3], color=sp.INK, lw=1.4)
        ax.text(v.mean(), 1 - k + 0.36, f'均值 {v.mean():.2f}', ha='center', fontsize=7)
    ax.set_yticks([1, 0], ['治疗组', '安慰剂组'])
    ax.set_ylim(-0.6, 1.75)
    ax.set_xlabel('log WBC（白细胞计数的对数）')
    ax.grid(axis='y', visible=False)
    sp.save(fig, FIG / 'c1_logwbc_groups')


if __name__ == '__main__':
    censor_timeline()
    hazard_shapes()
    theory_vs_km()
    hazard_limit()
    remission_km()
    logwbc_groups()
    df = st.remission()
    for rx in (1, 0):
        g = df[df.rx == rx]
        print('rx', rx, 'mean t', round(g.t.mean(), 2), 'sum t', g.t.sum(), 'fail', g.d.sum(),
              'hbar', round(g.d.sum() / g.t.sum(), 4), 'median', st.km_median(g.t, g.d),
              'mean logwbc', round(g.logwbc.mean(), 3))
    print(st.km(df[df.rx == 1].t, df[df.rx == 1].d))
