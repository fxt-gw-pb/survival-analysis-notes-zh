"""第 10 章数值核对：随机试验的事件数与样本量（Freedman 公式、两种由事件数外推样本量的公式、失访与交叉调整）。

运行：python3 code/ch10_check.py
"""
from math import exp, log, sqrt

from scipy.stats import norm


def z(p):
    return norm.ppf(p)


def nev(alpha, beta, D, R=1.0, zs=None):
    """公式 (1)/(3)：Freedman (1982) 所需事件数。zs 可指定书中取整后的 z 值。"""
    za, zb = zs if zs else (z(1 - alpha / 2), z(1 - beta))
    return ((za + zb) * (R * D + 1) / (sqrt(R) * (D - 1))) ** 2


def nev_schoenfeld(alpha, beta, D, R=1.0):
    """Schoenfeld (1983) 公式：(z+z)^2 (1+R)^2 / (R (ln D)^2)。"""
    return (z(1 - alpha / 2) + z(1 - beta)) ** 2 * (1 + R) ** 2 / (R * log(D) ** 2)


def power(NEV, D, alpha=0.05):
    zev = sqrt(NEV) * (D - 1) / (D + 1) - z(1 - alpha / 2)
    return zev, norm.cdf(zev)


def pev_formula1(lam, A, F):
    """公式 1：用中位随访时间 MF = A/2 + F，pEV = 1 - exp(-λ MF)。"""
    return 1 - exp(-lam * (A / 2 + F))


def pev_formula2(lam, A, F):
    """公式 2：入组时间在 [0, A] 上均匀分布、指数生存。"""
    return 1 - (exp(-lam * F) - exp(-lam * (A + F))) / (lam * A)


def total_n(NEV, lam1, lam0, A, F, R=1.0, formula=2):
    pev = pev_formula2 if formula == 2 else pev_formula1
    p1, p0 = pev(lam1, A, F), pev(lam0, A, F)
    pbar = R / (R + 1) * p1 + 1 / (R + 1) * p0
    return NEV / pbar, p1, p0, pbar


if __name__ == '__main__':
    print('== 第 III 节：D = 2，α = .05，1-β = .80')
    print('  NEV (R=1, z=1.96, 0.84) =', round(nev(.05, .2, 2, zs=(1.96, 0.84)), 2))
    zev, pw = power(100, 2)
    print(f'  100 个事件时 zEV = {zev:.3f}，power = {pw:.3f}')
    print('  NEV (R=2) =', round(nev(.05, .2, 2, R=2, zs=(1.96, 0.84)), 2))
    print('  D = ln S0 / ln S1 =', round(log(.74) / log(.86), 3))

    print('== 第 IV 节例 1：A=2, F=4, λ0=.10, λ1=.05, R=1, α=.05, β=.10')
    N1 = nev(.05, .1, 2, zs=(1.96, 1.282))
    print('  NEV =', round(N1, 3))
    for f in (1, 2):
        N, p1, p0, pb = total_n(N1, .05, .10, 2, 4, 1, f)
        print(f'  公式 {f}: pEV1 = {p1:.4f}, pEV0 = {p0:.4f}, 平均 = {pb:.4f}, N = {N:.2f}')

    print('== 第 IV 节例 2（结直肠癌）：m0=6, m1=10, A=15, F=12, R=2, β=.10')
    l0, l1 = log(2) / 6, log(2) / 10
    D = l0 / l1
    N2 = nev(.05, .1, D, R=2, zs=(1.96, 1.28))
    N, p1, p0, pb = total_n(N2, l1, l0, 15, 12, 2, 2)
    print(f'  λ0 = {l0:.4f}, λ1 = {l1:.4f}, D = {D:.3f}, NEV = {N2:.2f}')
    print(f'  pEV1 = {p1:.4f}, pEV0 = {p0:.4f}, N = {N:.2f}, N1 = {2 / 3 * N:.1f}, N0 = {N / 3:.1f}')

    print('== 第 V 节表：入组期与随访期对 N 的影响（NEV = 161, R = 1）')
    print('  NEV: 公式 (1) R=1 =', round(nev(.05, .1, D), 1), '；Schoenfeld R=1 =', round(nev_schoenfeld(.05, .1, D), 1))
    for A, F in [(12, 12), (12, 15), (12, 18), (15, 12), (15, 18), (18, 12), (18, 15), (18, 18)]:
        print(f'  A={A}, F={F}: N = {total_n(161, l1, l0, A, F, 1, 2)[0]:.1f}')

    print('== 失访与交叉')
    print('  270/(1-0.25) =', 270 / 0.75, '；600/(1-0.05-0.15)^2 =', 600 / 0.8 ** 2)
    print('  膨胀系数表：')
    for dt in (0, .01, .05, .10, .15, .20):
        print('   ', [round(1 / (1 - dc - dt) ** 2, 2) for dc in (0, .01, .05, .10, .15, .20)])

    print('== 练习 11–20：A=2, F=3, R=2, α=.05, β=.20, m0=1.5, m1=2.2')
    l0, l1 = log(2) / 1.5, log(2) / 2.2
    D = l0 / l1
    Ne = nev(.05, .2, D, R=2, zs=(1.96, 0.84))
    N, p1, p0, pb = total_n(Ne, l1, l0, 2, 3, 2, 2)
    print(f'  λ0 = {l0:.4f}, λ1 = {l1:.4f}, D = {D:.3f}, NEV = {Ne:.2f}')
    print(f'  pEV1 = {p1:.4f}, pEV0 = {p0:.4f}, 加权平均 = {pb:.4f}, N = {N:.2f}')
    n = int(-(-N // 1))
    nl = n / 0.75
    print(f'  取 N = {n}: N1 = {2 / 3 * n:.2f}, N0 = {n / 3:.2f}; 失访调整 {nl:.2f}；', end='')
    nl = int(-(-nl // 1))
    ni = nl / 0.85 ** 2
    print(f'取 {nl}: N1 = {2 / 3 * nl:.2f}, N0 = {nl / 3:.2f}; 交叉调整 {ni:.2f}', end='')
    ni = int(-(-ni // 1))
    print(f'，取 {ni}: N1 = {2 / 3 * ni:.2f}, N0 = {ni / 3:.2f}')

    print('== 测验：A=2, F=2, R=2, α=.05, β=.10, λ0=.10, λ1=.05')
    Nt = nev(.05, .1, 2, R=2, zs=(1.96, 1.282))
    print('  NEV =', round(Nt, 3))
    for f in (1, 2):
        N, p1, p0, pb = total_n(Nt, .05, .10, 2, 2, 2, f)
        print(f'  公式 {f}: pEV1 = {p1:.4f}, pEV0 = {p0:.4f}, 加权平均 = {pb:.4f}, N = {N:.2f}')
    N = total_n(Nt, .05, .10, 2, 2, 2, 2)[0]
    n = int(-(-N // 1))
    nl = n / 0.75
    print(f'  取 N = {n}: 失访调整 {nl:.2f} → N1 = {2 / 3 * nl:.2f}, N0 = {nl / 3:.2f}')
    nl = int(-(-nl // 1))
    ni = nl / 0.85 ** 2
    print(f'  取 {nl}: 交叉调整 {ni:.2f} → N1 = {2 / 3 * ni:.2f}, N0 = {ni / 3:.2f}')
    ni = int(-(-ni // 1))
    print(f'  取 {ni}: 入组速率 r = N/A = {ni / 2:.1f} 人/年；若 r_max = 600，A* = {ni / 600:.3f} 年')
    As = ni / 600
    N, p1, p0, pb = total_n(Nt, .05, .10, As, 2, 2, 2)
    Nstar = N / 0.75 / 0.85 ** 2
    print(f'  A* = {As:.3f}: pEV1 = {p1:.4f}, pEV0 = {p0:.4f}, N = {N:.2f}, 调整后 N* = {Nstar:.2f}, r* = {Nstar / As:.1f}')
    N, p1, p0, pb = total_n(Nt, .05, .10, 2, 4, 2, 2)
    Nstar = N / 0.75 / 0.85 ** 2
    print(f'  另一做法 A = 2, F = 4: pEV1 = {p1:.4f}, pEV0 = {p0:.4f}, N = {N:.2f}, N* = {Nstar:.2f}, r = {Nstar / 2:.1f}')
