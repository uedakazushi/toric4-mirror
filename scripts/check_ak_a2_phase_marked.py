"""Symbolic and finite checks for marked phase transport (N30)--(N38).

The computations do not establish the uniform Liouville or Floer statements.
Run with Python 3 and SymPy.
"""
import sympy as s

x, b, u, v, t, c, d, S, k, A = s.symbols("x b u v t c d S k A")
U, W = s.symbols("U W")

# (N38): elimination of v=A(x)/u, including divisibility at x=0.
h = x*b - t + (d+u)**2 + (c+A/u)**3
beta = -u**3*b-((c*u+A)**3-(c*u+S)**3)/x
p = u**3*(d+u)**2 + (c*u+S)**3-t*u**3
assert s.expand(x*beta-p+u**3*h) == 0
for a in range(1, 21):
    num = (c*u+S+k*x**a)**3-(c*u+S)**3
    assert s.rem(num, x, x) == 0

# (N33): regular extensions of the x-puncture inverses.
alpha = s.symbols("alpha")
for a in range(1, 21):
    # S=-k alpha**a at a root.
    q = k*sum(x**(a-1-j)*alpha**j for j in range(a))
    assert s.expand((x-alpha)*q-k*(x**a-alpha**a)) == 0

# Exact normalized coefficients of P for S large (S=l**5).
ell, z = s.symbols("ell z", positive=True)
expected = z**5+1 + 2*d*z**4/ell**3 + (d**2+c**3-t)*z**3/ell**6 + 3*c**2*z**2/ell**4 + 3*c*z/ell**2
assert s.expand(p.subs({u:ell**3*z, S:ell**5})/ell**15-expected)==0

# (N37): the constraint at a full-face tangency.
g1 = U**2+W**3-t
g2 = 2*(U-d)*U-3*(W-c)*W**2
assert s.expand(2*g1-g2-(5*W**3-2*t+2*d*U-3*c*W**2)) == 0
# Representative explicit bound: |t|,|c|,|d| <= B >= 1.
# For |W|=r >= 4B+4, |U| <= 2r**(3/2) <= 2r**2.
# Equation (N37) then requires 5*r**3 <= 2B+7B*r**2.
for B in range(1, 51):
    r = 4*B+4
    assert 5*r**3 > 2*B+7*B*r**2
    assert 5*r > 9*B
# Axis-face discriminants: derivative roots are shift centers.
for term, var, center, target in [
    (t-(d+u)**2-c**3, u, -d, t-c**3),
    (t-d**2-(c+v)**3, v, -c, t-d**2),
]:
    assert s.expand(s.diff(term,var).subs(var,center)) == 0
    assert s.expand(term.subs(var,center)-target) == 0

# The phases of u, t and beta along the five radial paths.
for j in range(5):
    assert 5*j % 5 == 0
    assert (2*j+3*j) % 5 == 0
    assert (3*j+2*j) % 5 == 0
# Scaling to unit radius: rho=l**6, u=l**3 u', v=l**2 v'.
assert 2*3 == 3*2 == 6
assert 3+2 == 5

# Monomial part of the radial vector in (N32).
r1,r2=s.symbols("r1 r2",positive=True)
for m1 in range(-3,4):
    for m2 in range(-3,4):
        logg=m1*s.log(r1)+m2*s.log(r2)
        Xg=sum(s.log(r)*r*s.diff(logg,r) for r in [r1,r2])
        assert s.expand(Xg-logg)==0
print("Marked phase model: elimination, puncture extensions, tangency, normalized roots, phase and radial identities OK.")
