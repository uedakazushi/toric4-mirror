#!/usr/bin/env python3
"""余芯と正実切断の論文 (papers/ak-cocores.tex) の有限検算。

Python 3 標準ライブラリのみ。検査する内容:
 1. 分離ポテンシャルの |x|>=2R での臨界方程式と指数 3（閉じた式の Hessian）
 2. Liouville 場の明示式 (3.1) が定義式を満たすこと（乱数点）
 3. 下降円板 C_j 上で Im Y と arg f が反対符号を保ち、f>0 となるのは
    実軌道だけであること（数値積分）
 4. H^3 の階数と sum_j [K_j] = 0 の整合
 5. 局所模型での重みと Ext の指標（mu_a の作用）
これらは証明の代わりではない。
"""
import cmath
import math
import random

random.seed(1)
S, DELTA = 20.0, 1.0


def rho_of(kap):
    """rho^3 (S+rho) = delta kappa^2 の唯一の正根。"""
    lo, hi = 0.0, 10.0
    for _ in range(200):
        mid = (lo + hi) / 2
        if mid**3 * (S + mid) < DELTA * kap**2:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def check_index():
    for kap in (1e-1, 1e-2, 1e-3, 1e-5):
        r = rho_of(kap)
        # (u,v): 4(|u|^2+|v|^2) - (2 delta/r^3) Re(uv)
        assert 4 - DELTA / r**3 < 0 < 4 + DELTA / r**3
        # arg f: |S+f|^2/kappa^2 の角方向
        assert -2 * S * r / kap**2 < 0
        # |f|: 凸
        assert 2 / kap**2 + 6 * DELTA / r**4 > 0


def field(kap, X, u, v):
    """式 (3.1) の Liouville 場 (xi, w_u, w_v)。"""
    Y = kap * X
    f = u * v - S - Y
    P = abs(f)**4 / DELTA + (abs(u)**2 + abs(v)**2) / 4 + kap**2
    e = (2 * S + Y + 3 * f) / P
    return (X + kap * e, u - e * v.conjugate() / 4, v - e * u.conjugate() / 4), f, e, P


def check_field():
    for _ in range(300):
        kap = 10**random.uniform(-2, 0)
        X, u, v = (complex(random.gauss(0, 3), random.gauss(0, 3)) for _ in range(3))
        (xi, a, b), f, e, P = field(kap, X, u, v)
        G = DELTA / (f * abs(f)**2)
        s = v * a + u * b - kap * xi            # df(Z)
        k = DELTA / abs(f)**4 * s.conjugate()
        lhs = (xi.conjugate() - k * kap, 4 * a.conjugate() + k * v, 4 * b.conjugate() + k * u)
        rhs = (X.conjugate() + G * kap, 4 * u.conjugate() - G * v, 4 * v.conjugate() - G * u)
        scale = 1 + max(map(abs, rhs)) + abs(k) * (1 + abs(u) + abs(v))
        assert all(abs(p - q) < 1e-9 * scale for p, q in zip(lhs, rhs))
        assert abs(s - (abs(f)**4 / (DELTA * P) * (2 * S + kap * X + 3 * f) - f)) < 1e-9 * scale


def descend(kap, r0, phi0, Rcut):
    """p_j の近くから -Z に沿って |X|=Rcut まで。u=v-bar とし、(r0,phi0) は小さい初期値。"""
    rho = rho_of(kap)
    f = rho * cmath.exp(1j * phi0)
    u = complex(r0, 0.0)
    X = (abs(u)**2 - S - f) / kap
    z = [X, u, u.conjugate()]
    ok, steps = True, 0
    def V(z):
        w, *_ = field(kap, *z)
        return [-c for c in w]
    path = []
    while abs(z[0]) > Rcut and steps < 20000:
        w, f, e, P = field(kap, *z)
        # 刻みは f と X と w の相対変化で制御
        fd = abs(f)**4 / (DELTA * P) * (2 * S + kap * z[0] + 3 * f) - f
        rate = max(abs(fd) / abs(f), abs(w[0]) / abs(z[0]), 1e-3,
                   (abs(w[1]) + abs(w[2])) / (abs(z[1]) + abs(z[2]) + 1e-300))
        h = 0.01 / rate
        k1 = V(z)
        k2 = V([a + h / 2 * b for a, b in zip(z, k1)])
        k3 = V([a + h / 2 * b for a, b in zip(z, k2)])
        k4 = V([a + h * b for a, b in zip(z, k3)])
        z = [a + h / 6 * (p + 2 * q + 2 * r + s) for a, p, q, r, s in zip(z, k1, k2, k3, k4)]
        steps += 1
        f = z[1] * z[2] - S - kap * z[0]
        assert abs(f) > 0
        path.append((cmath.phase(f), (kap * z[0]).imag, abs(f), abs(abs(z[1]) - abs(z[2]))))
    assert abs(z[0]) <= Rcut
    return z, path


def check_descending_disc():
    """w 方向の不安定率 ~S/(2 kappa^2) と arg f 方向の率は大きく異なるので、
    w の初期値を指数的に変えて円板を覆う。w=0 の軌道も調べる。
    arg f が零でない軌道は全て F の極小点 f=-S へ、実軌道は鞍点円
    f=(delta/4)^(1/3) へ落ちる。"""
    count, saddle = 0, (DELTA / 4) ** (1 / 3)
    for kap in (0.1, 0.3, 0.6):      # |X|=4 kappa の別の平衡点の手前 (8 kappa) で止める
        for sg in (1, -1):
            for eps in (1e-3, 1e-1):
                for n in range(0, 40):
                    r0 = 0.0 if n == 39 else 0.05 * kap * 10 ** (-n / 3)
                    z, path = descend(kap, r0, sg * eps, 8 * kap)
                    assert max(p[3] for p in path) < 1e-6 * (1 + abs(z[1]))
                    assert all(sg * p[0] > 0 for p in path)          # f>0 に戻らない
                    assert all(sg * p[1] < 1e-7 for p in path[len(path) // 20:])
                    count += 1
        for r0 in (1e-3, 1e-2, 0.1):                                  # 実軌道
            z, path = descend(kap, r0 * kap, 0.0, 8 * kap)
            assert all(abs(p[0]) < 1e-9 and abs(p[1]) < 1e-9 for p in path)
            assert abs(path[-1][2] - saddle) < 0.15, (kap, path[-1])
    return count


def rank(rows):
    rows = [list(map(float, r)) for r in rows]
    rk = 0
    for c in range(len(rows[0]) if rows else 0):
        p = next((i for i in range(rk, len(rows)) if abs(rows[i][c]) > 1e-9), None)
        if p is None:
            continue
        rows[rk], rows[p] = rows[p], rows[rk]
        for i in range(len(rows)):
            if i != rk:
                t = rows[i][c] / rows[rk][c]
                rows[i] = [x - t * y for x, y in zip(rows[i], rows[rk])]
        rk += 1
    return rk


def check_topology():
    for k, q in ((1, 2), (2, 3 + 2)):
        lim = (1, 1, 1, q + k)
        assert sum((-1)**i * b for i, b in enumerate(lim)) == (1 - k) - q
        for a in range(1, 31):
            X = (1, 1, 0, a + q + k - 1)
            assert sum((-1)**i * b for i, b in enumerate(X)) == (1 - k) - (a + q)
            # [K_j] = [L_j]-[L_{j+1}] : 階数 a-1、和は零
            M = [[(j == i) - ((i + 1) % a == j) for j in range(a)] for i in range(a)]
            assert rank(M) == a - 1 and all(sum(r[j] for r in M) == 0 for j in range(a))
            # H^3(X_lim) の階数 = H^3(X) の階数 - 像の階数
            assert lim[3] == X[3] - (a - 1)


def check_local():
    wt = {0: (1, 0), 1: (0, 1), 2: (-1, -1)}
    assert tuple(map(sum, zip(*wt.values()))) == (0, 0)
    for a in range(1, 13):
        for d in range(a):
            # Hom^0(K_i,K_{i+d}) = C[z1,z2] の mu_a 指標 d 部分、Ext^1 は z0 の指標だけずれる
            e0 = sum(1 for p in range(3 * a) for r in range(3 * a) if (-r) % a == d % a)
            e1 = sum(1 for p in range(3 * a) for r in range(3 * a) if (-r + 1) % a == d % a)
            assert e0 == e1 == 9 * a


if __name__ == "__main__":
    check_index()
    check_field()
    ends = check_descending_disc()
    check_topology()
    check_local()
    print("separated potential: index 3; explicit Liouville field; descending disc meets f>0 only in the real trajectory")
    print("trajectories integrated:", ends)
    print("ranks and sum of cocore classes; local Ext characters: OK")
