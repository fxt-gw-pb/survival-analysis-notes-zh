"""第 8 章核对：Weibull PH + gamma 共享脆弱（按病人聚类）的极大似然估计（膀胱癌 CP 数据）。

病人 i 的各区间 (t0, t1]、事件 d；条件于脆弱 α_i 的风险为 α_i λ p t^{p-1}，λ = exp(Xβ)。
对 α ~ gamma(均值 1，方差 θ) 积分后，病人 i 的似然为
  Π_j h(t1_ij)^{d_ij} · θ^{D_i} Γ(1/θ + D_i)/Γ(1/θ) · (1 + θ C_i)^{-(1/θ + D_i)}，
其中 D_i = Σ_j d_ij，C_i = Σ_j [H(t1_ij) - H(t0_ij)]，H(t) = λ t^p。
"""
from pathlib import Path

import numpy as np, pandas as pd
from scipy.optimize import minimize
from scipy.special import gammaln
from scipy.stats import norm, chi2

d = pd.read_csv(Path(__file__).resolve().parent / 'data' / 'bladder_cp.csv')
d = d[d.stop > d.start].reset_index(drop=True)
X = np.column_stack([d['tx'], d['num'], d['size'], np.ones(len(d))])
t0, t1, ev = d.start.values.astype(float), d.stop.values.astype(float), d.event.values
gid = pd.factorize(d.id)[0]
G = gid.max() + 1


def negll(par, frail=True):
    b, lnp = par[:4], par[4]
    p = np.exp(lnp)
    lam = np.exp(X @ b)
    loghaz = np.log(lam) + lnp + (p - 1) * np.log(t1)
    dH = lam * (t1 ** p - t0 ** p)
    if not frail:
        return -(np.sum(ev * loghaz) - np.sum(dH))
    th = np.exp(par[5])
    D = np.bincount(gid, ev, G)
    C = np.bincount(gid, dH, G)
    ll = (np.sum(ev * loghaz) + np.sum(D * np.log(th) + gammaln(1 / th + D) - gammaln(1 / th)
                                         - (1 / th + D) * np.log1p(th * C)))
    return -ll


def fit(frail):
    x0 = np.r_[-0.4, 0.15, 0, -2.5, 0.0] if not frail else np.r_[-0.4, 0.15, 0, -2.5, 0.0, -0.7]
    r = minimize(negll, x0, args=(frail,), method='BFGS', options={'gtol': 1e-8, 'maxiter': 5000})
    return r


def hess(f, x, eps=1e-4):
    k = len(x); H = np.zeros((k, k))
    for i in range(k):
        for j in range(k):
            e_i = np.eye(k)[i] * eps; e_j = np.eye(k)[j] * eps
            H[i, j] = (f(x + e_i + e_j) - f(x + e_i - e_j) - f(x - e_i + e_j) + f(x - e_i - e_j)) / (4 * eps ** 2)
    return H


SUM_LOG_T = np.sum(np.log(t1[ev == 1]))   # Stata 的 streg 对数似然多出 Σ ln t（事件者），见第 7 章
if __name__ == '__main__':
    names = ['tx', 'num', 'size', '_cons', 'ln_p', 'ln_the']
    r0, r1 = fit(False), fit(True)
    se = np.sqrt(np.diag(np.linalg.inv(hess(lambda x: negll(x, True), r1.x))))
    for n, b, s in zip(names, r1.x, se):
        print(f'{n:7s} coef {b:8.3f}  se {s:6.3f}  z {b / s:6.2f}  P {2 * norm.sf(abs(b / s)):.3f}')
    p, th = np.exp(r1.x[4]), np.exp(r1.x[5])
    print(f'p = {p:.3f}  1/p = {1 / p:.3f}  theta = {th:.3f}')
    print(f'LL frailty (R scale) {-r1.fun:.5f}  (Stata scale) {-r1.fun + SUM_LOG_T:.5f}')
    print(f'LL no frailty (Stata scale) {-r0.fun + SUM_LOG_T:.5f}')
    lr = 2 * (r0.fun - r1.fun)
    print(f'LR test theta=0: chibar2(01) = {lr:.2f}, P = {0.5 * chi2.sf(lr, 1):.3f}')
    b, s = r1.x[0], se[0]
    print(f'HR tx = {np.exp(b):.3f}, 95% CI = ({np.exp(b - 1.96 * s):.3f}, {np.exp(b + 1.96 * s):.3f})')
