"""第 7 章核对：Weibull PH + gamma 脆弱项（非共享）的极大似然估计（vets 数据）。

无条件生存 S_U(t) = [1 - θ ln S(t)]^(-1/θ)，无条件风险 h_U(t) = h(t) / [1 - θ ln S(t)]，
其中 S(t) = exp(-λ t^p)，λ = exp(Xβ)。对数似然 = Σ d_i ln h_U(t_i) + ln S_U(t_i)。
"""
from pathlib import Path

import numpy as np, pandas as pd
from scipy.optimize import minimize

v = pd.read_csv(Path(__file__).resolve().parent / 'data' / 'vets.csv')
X = np.column_stack([np.ones(len(v)), v.trt, v.karno, v.diagtime, v.age, v.prior])
t, dlt = v.time.values.astype(float), v.status.values


def negll(par, frail=True):
    b, lnp = par[:6], par[6]
    p = np.exp(lnp)
    lam = np.exp(X @ b)
    H = lam * t ** p                      # -ln S(t)
    h = lam * p * t ** (p - 1)
    if not frail:
        return -np.sum(dlt * np.log(h) - H)
    th = np.exp(par[7])
    den = 1 + th * H
    return -np.sum(dlt * (np.log(h) - np.log(den)) - np.log(den) / th)


def fit(frail):
    x0 = np.r_[-2.7, 0.1, -0.03, 0, 0, 0, 0.0] if not frail else np.r_[-2.7, 0.1, -0.03, 0, 0, 0, 0.3, -0.5]
    r = minimize(negll, x0, args=(frail,), method='BFGS', options={'gtol': 1e-7, 'maxiter': 5000})
    r = minimize(negll, r.x, args=(frail,), method='Nelder-Mead', options={'xatol': 1e-9, 'fatol': 1e-10, 'maxiter': 40000})
    return r


SUM_LOG_T = np.sum(np.log(t[dlt == 1]))   # Stata 的 streg 对数似然不含 -Σ ln t_i（事件者）
if __name__ == '__main__':
    for frail in (False, True):
        r = fit(frail)
        b = r.x
        print('frailty' if frail else 'no frailty', 'coef', np.round(b[:6], 3), 'p', round(np.exp(b[6]), 3),
              'theta', round(np.exp(b[7]), 3) if frail else '-', 'LL(R scale)', round(-r.fun, 3),
              'LL(Stata scale)', round(-r.fun + SUM_LOG_T, 3))
    print('sum log t', round(SUM_LOG_T, 3))
