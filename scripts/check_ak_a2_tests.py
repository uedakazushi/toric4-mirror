#!/usr/bin/env python3
"""Finite checks for the normal restriction tests, (N12)--(N15).
Checks character/Koszul combinatorics, the integral tube-charge basis,
and cyclic arc/ray labels of (N16)--(N20), not Floer calculations,
Viterbo adjunction, smoothness, or the geometric comparison.
"""
from itertools import combinations
from sympy import Matrix, eye, zeros

for m in range(2, 21):
    # Shift of a character (cyclic indexing).
    S = Matrix(m, m, lambda i, j: int((i-j) % m == 1))
    E = eye(m)
    weights = (1, -1, 0)
    ext = [zeros(m) for _ in range(4)]
    for d in range(4):
        for inds in combinations(range(3), d):
            ext[d] += S ** sum(weights[i] for i in inds)
    assert ext[0] == E == ext[3]
    assert ext[1] == ext[2] == E + S + S.T
    assert sum(((-1)**d * ext[d] for d in range(4)), zeros(m)) == zeros(m)
    assert ext[1]*E == ext[2]  # degree-one/two multiplicities
    if m == 5:
        print("m=5: Ext^0=Ext^3=I, Ext^1=Ext^2=I+S+S^-1; point class Euler zero")

    # A choice of integral basis: character coordinates in K0;
    # differences along the chain together with an endpoint.
    evaluation = Matrix.hstack(E[:, 0], *(E[:, i]-E[:, i-1] for i in range(1, m)))
    assert abs(evaluation.det()) == 1
    for a in range(0, 11):
        # abstract unimodular change of basis on the tube summand;
        # the punctures are independent coordinates.
        from sympy import diag
        normal = diag(evaluation, eye(a)) if a else evaluation
        assert abs(normal.det()) == 1
print("character/tube lattice checks passed (m=2..20, a=0..10)")

# Cyclic sectors of unit circle in units of pi/m: root at 2j,
# positive-section lift at 2i+1.  Exact angular combinatorics only.
for m in range(3, 21):
    E = eye(m)
    hits = Matrix(m, m, lambda i, j: int(0 < ((2*int(i)+1)-2*int(j)) % (2*m) < 2))
    assert hits == E
    # In H_2, choose interior torus followed by consecutive differences.
    # F_0,...,F_{m-2} are the consecutive spheres; F_{m-1} is
    # the torus minus their sum (as in the annulus sweep).
    from sympy import ones
    cyclic = Matrix.hstack(*(E[:, j+1] for j in range(m-1)),
                           E[:, 0]-sum((E[:, j+1] for j in range(m-1)), zeros(m, 1)))
    assert abs(cyclic.det()) == 1
    assert cyclic * ones(m, 1) == E[:, 0]
    differences = Matrix.hstack(*(E[:, (j+1) % m]-E[:, j] for j in range(m)))
    assert differences.rank() == m-1
    assert differences * ones(m, 1) == zeros(m, 1)
print("cyclic arc/ray labels and integral change of basis passed (m=3..20)")
