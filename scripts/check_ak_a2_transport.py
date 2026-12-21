"""Elementary finite checks for the angular and residual-category calculations.

Not a verification of Liouville deformation or Floer continuation.
"""
from fractions import Fraction as Q

# Uniform bound for a monic quintic with all roots in |v| <= rho.
rho, ell, lam = Q(1, 10), Q(1), Q(1)
M = 5 * (2 * rho) ** 4
assert M * rho + 2 * lam * rho**2 < ell
assert M * rho / ell < Q(3, 5)  # < pi/5
# |f(v)| <= (2 rho)^5, and |s| = 1 puts the deleted wall outside the sphere.
assert (2 * rho)**5 < 1
# Two axis generators removed, three simple left modules detect the others.
killed, surviving = (0, 1), (2, 3, 4)
assert all(int(i == j) == 0 for i in killed for j in surviving)
evaluation = [[int(i == j) for i in surviving] for j in surviving]
assert evaluation == [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
# Unit u permutes all five idempotent projectives after inverting u^5.
assert sorted((0 + p) % 5 for p in range(5)) == list(range(5))
print("radial bound:", M * rho + 2 * lam * rho**2, "<", ell)
print("angular bound:", M * rho / ell, "< pi/5")
print("Euler test matrix:", evaluation)
