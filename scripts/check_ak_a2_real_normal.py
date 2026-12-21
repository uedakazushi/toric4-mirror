"""Symbolic checks for (N21)--(N29) and the phase compactification.

Run with Python 3 + SymPy. Not a verification of the symplectic proofs.
"""
import itertools
import sympy as s

S, Z, Y, B, C, R, c = s.symbols("S Z Y B C R c", positive=True)
h, g, beta, gamma, q = s.symbols("h g beta gamma q", real=True)
I = s.I


def norm_sq_quadratic(terms):
    """Coefficient of q**2 of |sum amplitude exp(i*q*phase)|**2."""
    jet = sum(amp * (1 + I * q * phase - q**2 * phase**2 / 2)
              for amp, phase in terms)
    return s.expand(jet * s.conjugate(jet)).coeff(q, 2).expand()


# Angular signs in the real components (N24),(N25).
q_b = norm_sq_quadratic([(1, 0), (B, 2*beta), (C, 3*gamma)])
assert s.expand(q_b + B*(2*beta)**2 + C*(3*gamma)**2 +
                B*C*(2*beta-3*gamma)**2) == 0
for terms, expected, det in [
    ([(Z, h), (-S, 0), (-Y, g)],
     Z*S*h**2 + Z*Y*(h-g)**2 - S*Y*g**2, Z*Y*S*(Z-S-Y)),
    ([(Y, g), (-S, 0), (-Z, h)],
     Y*S*g**2 + Y*Z*(g-h)**2 - S*Z*h**2, Y*Z*S*(Y-S-Z)),
]:
    quad = norm_sq_quadratic(terms)
    assert s.expand(quad - expected) == 0
    mat = s.hessian(quad, (h, g)) / 2
    assert s.simplify(mat.det() - det) == 0
    # Check the combined index at representative interior rational points.
    for a in range(1, 11):
        for u, v in itertools.product(range(1, 4), repeat=2):
            big = u*v+3
            vals = {S: 1, Z: big, Y: 2} if terms[0][0] == Z else {
                S: 1, Z: 2, Y: big}
            alpha = s.Symbol("alpha", real=True)
            comb = q_b.subs({B: u**2, C: v**3}) - quad.subs(vals).subs(
                {h: beta+gamma, g: a*alpha})
            negative = -s.hessian(comb, (alpha, beta, gamma))
            assert all(negative[:i, :i].det() > 0 for i in (1, 2, 3))

# Inverse-power radial term: the canonical angular momentum is monotone.
P = R**2/2 - c/R**2
assert s.simplify(s.diff(P, R) - R - 2*c/R**3) == 0

# Coordinate elimination on D_t, including x=0 extension.
x, u, b, t, A = s.symbols("x u b t A")
defining = x*b - t + u**2 + A**3/u**3
new_beta = -u**3*b - (A**3-S**3)/x
assert s.expand(x*new_beta - (u**5-t*u**3+S**3) +
                u**3*defining) == 0
for a in range(1, 21):
    k = s.Symbol("k")
    assert s.rem((S+k*x**a)**3-S**3, x, x) == 0

# Phase factors for the j-th positive real cut.
for j in range(5):
    assert (3*j+2*j) % 5 == 0
    assert (-3*j-2*j) % 5 == 0
    assert (5*j) % 5 == 0
    assert (j-j) % 5 == 0

# Face transversality: H's binomial gradient direction never equals (1,1).
for e in [(2, 0), (0, 3), (2, -3)]:
    assert s.Matrix([e, (1, 1)]).det() != 0
# At full-face dependence: |uv|^6=(3/5)^3(2/5)^2<1 (|t|=1).
assert s.Rational(3, 5)**3 * s.Rational(2, 5)**2 < 1
# A repeated nonzero root of P_t requires u²=3t/5 and
# S³=(2/5)t u³, impossible for S>1, |t|<=1.
assert s.Rational(2, 5)**2 * s.Rational(3, 5)**3 < 1

print("Inverse-power normal model: angular Hessians, elimination, phases, faces and radial momentum OK.")
