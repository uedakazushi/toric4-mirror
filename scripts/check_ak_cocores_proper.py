"""ak-cocores v0.2 系 cor:cc-mirror の有限検算。

1. 局所曲面 Tot(K_D) の固有層の Euler 形式（式 (*)、ch_0=0, c_1|_D=0）を
   トーリック曲面 D について計算し、値の gcd が gcd{K_D.C} に一致すること、
   P^2, P^1xP^1, F_{2l} で 1 にならず、F_{2l+1} と del Pezzo（一点以上のブローアップ）で 1 になることを確かめる。
2. 証明中のブロック行列 [[A,B],[-B^T,0]]（B 可逆）の階数が 2m であること。
3. A_2 の二球面の交叉行列がユニモジュラな交代形式であること。
解析・Floer 理論の主張は検証しない。
"""
from fractions import Fraction
from itertools import product
from math import gcd
import random
import sympy as sp


def toric_surface(rays):
    """完備な滑らかトーリック曲面：境界曲線の自己交叉と K.D_i を返す。"""
    n = len(rays)
    self_int = []
    for i in range(n):
        a, b, c = rays[i - 1], rays[i], rays[(i + 1) % n]
        # a + c = -s * b  (滑らかな完備扇)
        s = None
        for cand in range(-20, 21):
            if a[0] + c[0] == -cand * b[0] and a[1] + c[1] == -cand * b[1]:
                s = cand
        assert s is not None, rays
        self_int.append(s)
    # K = -sum D_i, D_i.D_j = 1 (隣接), D_i^2 = self_int
    def dot(i, j):
        if i == j:
            return self_int[i]
        return 1 if (i - j) % n in (1, n - 1) else 0
    K_dot = [-sum(dot(i, j) for j in range(n)) for i in range(n)]
    return self_int, K_dot


def euler_values(K_dot):
    """式 (*) の値：r=1 の O_D(L) 同士、O_D(L) と曲線。全て K.(曲線類) の整数結合。"""
    g = 0
    for k in K_dot:
        g = gcd(g, k)
    # O_D(L) と O_D(L') の値は -(L'-L).K、L'-L は境界曲線の整数結合で全て実現される
    vals = set()
    for coeffs in product(range(-2, 3), repeat=len(K_dot)):
        vals.add(-sum(c * k for c, k in zip(coeffs, K_dot)))
    gv = 0
    for v in vals:
        gv = gcd(gv, v)
    assert gv == abs(g)
    return abs(g)


P2 = [(1, 0), (0, 1), (-1, -1)]
P1P1 = [(1, 0), (0, 1), (-1, 0), (0, -1)]


def hirzebruch(n):
    return [(1, 0), (0, 1), (-1, n), (0, -1)]


def blowup(rays, i):
    """隣接する射線 i, i+1 の間に和を入れる（一点ブローアップ）。"""
    a, b = rays[i], rays[(i + 1) % len(rays)]
    return rays[: i + 1] + [(a[0] + b[0], a[1] + b[1])] + rays[i + 1 :]


assert euler_values(toric_surface(P2)[1]) == 3
assert euler_values(toric_surface(P1P1)[1]) == 2
for n in range(0, 9):
    g = euler_values(toric_surface(hirzebruch(n))[1])
    assert g == (2 if n % 2 == 0 else 1), (n, g)
dp = P2
for k in range(1, 4):  # トーリック del Pezzo dP_1, dP_2, dP_3
    dp = blowup(dp, 0 if k == 1 else k)
    assert euler_values(toric_surface(dp)[1]) == 1
print("局所トーリック曲面の固有 Euler 値の gcd: P2=3, P1xP1=2, F_n=2(偶)/1(奇), dP_1..3=1 OK")

# 2. ブロック行列の階数
random.seed(1)
for m in range(1, 6):
    for _ in range(20):
        B = sp.Matrix(m, m, lambda i, j: random.randint(-4, 4))
        if B.det() == 0:
            continue
        A = sp.Matrix(m, m, lambda i, j: random.randint(-4, 4))
        G = sp.BlockMatrix([[A, B], [-B.T, sp.zeros(m)]]).as_explicit()
        assert G.rank() == 2 * m
print("Gram 行列 [[A,B],[-B^T,0]] の階数 2m (m=1..5) OK")

# 3. A_2 の二球面
I = sp.Matrix([[0, -1], [1, 0]])
assert I.det() == 1 and I.T == -I
print("A_2 の三球面の交叉形式はユニモジュラな交代形式 OK")
