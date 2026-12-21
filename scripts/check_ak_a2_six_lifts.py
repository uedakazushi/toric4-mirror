#!/usr/bin/env python3
"""Finite algebraic checks for N39--N46 (not a Floer/transport proof)."""
from sympy import symbols, expand, Matrix, eye, zeros

# phase exponents in units of 2*pi/30, so both q_n and its chosen fifth
# root as well as omega are integral.  Multiplication adds exponents.
pairs = []
for n in range(6):
    qn = 5*n
    u, v, b = 15*n, -10*n, 0
    assert (u+v-qn) % 30 == 0
    assert (2*u-b) % 30 == (3*v-b) % 30 == 0
    labels = n % 2, -n % 3
    assert (3*labels[0]+2*labels[1]-n) % 6 == 0
    ell = 2*n % 5
    assert (u-3*n-6*ell) % 30 == 0
    assert (v-2*n+6*ell) % 30 == 0
    assert (-6*n-12*ell) % 30 == 0
    # q=-q_n uses the real angle pi*(n+3)/3;
    # the phase is a fifth-root phase of t after transformation.
    assert (-6*(n+3)) % 6 == 0
    # conjugation x,b,u -> conjugates, v -> q_n^(-4) conjugate:
    # multiplies the conjugate of f_q by q_n^2 for both signs of q.
    for m in (n, n+3):
        assert (-4*qn-2*qn) % 30 == 0
        assert (5*m-(-5*m+2*qn)) % 30 == 0
        assert (-6*m+2*3*m) % 30 == 0
        assert (-6*m+3*2*m) % 30 == 0
    pairs.append((labels, ell))
assert pairs == [((0,0),0),((1,2),2),((0,1),4),((1,0),1),((0,2),3),((1,1),0)]

# symbolic identities for (N40), writing q=z^5
z,x,b,u,v,A,t = symbols('z x b u v A t', nonzero=True)
assert expand((x*z**-6*b+(z**-3*u)**2+(z**-2*v)**3-z**-6*t)
              - z**-6*(x*b+u*u+v**3-t)) == 0
assert expand((z**-3*u*z**-2*v-A)-z**-5*(u*v-z**5*A)) == 0
# volume ratio Omega_M / f_q is 1; the J phase rotation is the same.
assert z**-3*z**-2/z**-5 == 1

# The two-restriction charge matrix of the neutral, normal, and aligned
# lifts has primitive rank a+11, including for arbitrary relative parity.
for a in (1,2,5,9):
    size = a+11
    E = eye(size)
    incidence = zeros(5,6)
    for n, (_,ell) in enumerate(pairs):
        incidence[ell,n] = 1
    assert incidence.rank() == 5
    assert incidence.nullspace() == [Matrix([-1,0,0,0,0,1])]
    for mask in range(64):
        signs = Matrix.diag(*[(-1)**((mask >> n)&1) for n in range(6)])
        aligned = E[:, :6] + E[:, 6:11] * incidence * signs
        F = E.row_join(aligned)
        relations = (-aligned).col_join(eye(6))
        assert F*relations == zeros(size,6)
        assert F[:, :size].det() == 1
print('N39--N46: phase, conjugation, residue, six-to-five incidence and charge checks passed')
