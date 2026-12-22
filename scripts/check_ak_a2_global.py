"""Symbolic identities for the one-row degeneration. Requires Python 3 and SymPy.

These checks concern local polynomials and real quadratic forms only.
They do not check compactness, the relative Weinstein comparison or HMS.
"""
import sympy as sp

u, v, c, d, b, x, k, S, a = sp.symbols("u v c d b x k S a")
H = 1 - (u + d)**2 - (v + c)**3
Y = k*x**a
f = u*v - S - Y
scale = lambda g: sp.simplify(a*k*sp.diff(g, k) - x*sp.diff(g, x) + b*sp.diff(g, b))
assert scale(x*b - H) == scale(f) == 0
weighted = lambda g: 3*u*sp.diff(g, u) + 2*v*sp.diff(g, v)
assert sp.expand(weighted(H) - 6*(H - 1 + d*(u+d) + c*(v+c)**2)) == 0
assert weighted(f) == 5*u*v
P = u**3*(1 - (u+d)**2) - (S+c*u)**3
assert sp.cancel(u**3*H.subs(v, S/u) - P) == 0
for sign in (1, -1):
    poly = sp.Poly(P.subs({S: 101, c: 2, d: 3*sign}), u)
    assert poly.degree() == 5 and poly.eval(0) and poly.is_sqf

# Real (u,v) block from the squared absolute value before the positive power.
U, V, W, Z = coords = sp.symbols("U V W Z", real=True)
uv = (U+sp.I*V)*(W+sp.I*Z)
r = sp.symbols("r", positive=True)
h = sp.hessian((uv-r)*(sp.conjugate(uv)-r), coords).subs(dict.fromkeys(coords, 0))
assert h.eigenvals() == {-2*r: 2, 2*r: 2}
# Set the coefficient of Re(zeta) equal to 2 delta / r^3 at the critical point.
delta = sp.symbols("delta", positive=True)
F = 2*delta*U/r**3 + delta/(U**2+V**2)
point = {U: r, V: 0}
assert all(sp.diff(F, y).subs(point) == 0 for y in (U, V))
assert sp.hessian(F, (U, V)).subs(point) == delta*r**(-4)*sp.diag(6, -2)
print("OK: scaling, weighted derivative, quintic, real Hessian blocks (2,2) and (1,1)")
