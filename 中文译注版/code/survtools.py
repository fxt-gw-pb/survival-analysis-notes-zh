"""译注版作图用的小工具：Kaplan-Meier 估计与数据读取（纯 numpy 实现，便于对照公式）。"""
from pathlib import Path

import numpy as np
import pandas as pd

DATA = Path(__file__).resolve().parent / 'data'


def remission():
    """Freireich 等 (1963) 白血病缓解数据（原书扩展版，含 log WBC）。rx=1 治疗组，rx=0 安慰剂组。"""
    return pd.read_csv(DATA / 'remission.csv')


def km(t, d):
    """返回 KM 表：有序失效时间 t(f)、m_f、n_f（风险集人数）、S(t(f))。"""
    t = np.asarray(t, float)
    d = np.asarray(d, int)
    times = np.unique(t[d == 1])
    rows = []
    s = 1.0
    for tf in times:
        n = int(np.sum(t >= tf))
        m = int(np.sum((t == tf) & (d == 1)))
        s *= (n - m) / n
        rows.append((tf, m, n, s))
    return pd.DataFrame(rows, columns=['t', 'm', 'n', 'S'])


def km_step(t, d, tmax=None):
    """返回可直接画阶梯图的 (x, y)，从 (0, 1) 开始，延伸到最大观测时间。"""
    tab = km(t, d)
    x = np.r_[0, tab['t'].values]
    y = np.r_[1, tab['S'].values]
    end = tmax if tmax is not None else float(np.max(t))
    x = np.r_[x, end]
    y = np.r_[y, y[-1]]
    return x, y


def km_median(t, d):
    """KM 中位生存时间：S(t) 首次 ≤ 0.5 的时间；若始终 > 0.5 则返回 None。"""
    tab = km(t, d)
    hit = tab[tab['S'] <= 0.5]
    return None if hit.empty else float(hit['t'].iloc[0])


def vets():
    """VA 肺癌试验数据（R survival::veteran 导出）。karno 即原书的 performance status。"""
    return pd.read_csv(DATA / 'vets.csv')


def risk_table(t, d, g):
    """合并所有组的有序失效时间，返回每个时间点各组的 m_if 与 n_if（g 为组标签数组）。"""
    t = np.asarray(t, float)
    d = np.asarray(d, int)
    g = np.asarray(g)
    groups = list(dict.fromkeys(sorted(g)))
    times = np.unique(t[d == 1])
    rows = []
    for tf in times:
        row = {'t': tf}
        for k in groups:
            sel = g == k
            row[f'm{k}'] = int(np.sum((t[sel] == tf) & (d[sel] == 1)))
            row[f'n{k}'] = int(np.sum(t[sel] >= tf))
        rows.append(row)
    return pd.DataFrame(rows), groups


def weighted_logrank(t, d, g, weight='logrank', p=0, q=0):
    """两组或多组的加权 log-rank 检验，返回 (chi2, df, O, E)。

    weight: 'logrank' (w=1), 'wilcoxon' (w=n_f), 'tarone' (w=sqrt n_f),
            'peto' (w = Peto 的合并生存估计), 'fh' (w = S_KM(t_{f-1})^p [1-S_KM(t_{f-1})]^q)
    """
    tab, groups = risk_table(t, d, g)
    G = len(groups)
    m = np.array([tab[f'm{k}'] for k in groups]).T  # k x G
    n = np.array([tab[f'n{k}'] for k in groups]).T
    mf, nf = m.sum(1), n.sum(1)
    if weight == 'logrank':
        w = np.ones(len(tab))
    elif weight == 'wilcoxon':
        w = nf.astype(float)
    elif weight == 'tarone':
        w = np.sqrt(nf)
    elif weight == 'peto':
        w = np.cumprod(1 - mf / (nf + 1))
    elif weight == 'fh':
        s = np.cumprod(1 - mf / nf)
        s_prev = np.r_[1.0, s[:-1]]
        w = s_prev ** p * (1 - s_prev) ** q
    else:
        raise ValueError(weight)
    e = n * (mf / nf)[:, None]
    U = (w[:, None] * (m - e)).sum(0)
    V = np.zeros((G, G))
    for f in range(len(tab)):
        if nf[f] < 2:
            continue
        c = mf[f] * (nf[f] - mf[f]) / (nf[f] ** 2 * (nf[f] - 1))
        V += w[f] ** 2 * c * (np.diag(n[f] * nf[f]) - np.outer(n[f], n[f]))
    Ur, Vr = U[:-1], V[:-1, :-1]
    chi2 = float(Ur @ np.linalg.solve(Vr, Ur))
    return chi2, G - 1, m.sum(0), e.sum(0)


def greenwood(t, d):
    """KM 表加上 Greenwood 方差与线性 95% CI。"""
    tab = km(t, d)
    tab['term'] = tab['m'] / (tab['n'] * (tab['n'] - tab['m']))
    tab['cum'] = tab['term'].cumsum()
    tab['var'] = tab['S'] ** 2 * tab['cum']
    se = np.sqrt(tab['var'])
    tab['lo'] = (tab['S'] - 1.96 * se).clip(lower=0)
    tab['hi'] = (tab['S'] + 1.96 * se).clip(upper=1)
    return tab


def cox_breslow(t, d, X, beta):
    """Breslow 处理结的 Cox 对数偏似然，以及 Breslow 基线累积风险（X=0 处）。"""
    t = np.asarray(t, float)
    d = np.asarray(d, int)
    X = np.atleast_2d(np.asarray(X, float))
    if X.shape[0] != len(t):
        X = X.T
    eta = X @ np.atleast_1d(beta)
    r = np.exp(eta)
    ll = 0.0
    times = np.unique(t[d == 1])
    H = []
    for tf in times:
        ev = (t == tf) & (d == 1)
        risk = t >= tf
        s = r[risk].sum()
        ll += eta[ev].sum() - ev.sum() * np.log(s)
        H.append(ev.sum() / s)
    return ll, times, np.cumsum(H)


def cox_fit(t, d, X, strata=None):
    """（分层）Cox 模型，Breslow 处理结。返回 beta、对数偏似然、各层基线累积风险 {层: (时间, H0)}（X=0 处）。"""
    from scipy import optimize
    t = np.asarray(t, float)
    d = np.asarray(d, int)
    X = np.asarray(X, float).reshape(len(t), -1)
    g = np.zeros(len(t), int) if strata is None else np.asarray(strata)
    levels = list(dict.fromkeys(sorted(g)))

    def nll(b):
        return -sum(cox_breslow(t[g == s], d[g == s], X[g == s], b)[0] for s in levels)

    res = optimize.minimize(nll, np.zeros(X.shape[1]), method='BFGS')
    base = {}
    for s in levels:
        _, times, H0 = cox_breslow(t[g == s], d[g == s], X[g == s], res.x)
        base[s] = (times, H0)
    return res.x, -res.fun, base


def loglog(S):
    """-ln(-ln S)，只保留 0<S<1 的点。"""
    S = np.asarray(S, float)
    ok = (S > 0) & (S < 1)
    out = np.full_like(S, np.nan)
    out[ok] = -np.log(-np.log(S[ok]))
    return out
