#!/usr/bin/env python3
"""Finite checks for the normal restriction tests, (N12)--(N15).
Checks character/Koszul combinatorics and the integral tube-charge basis,
not Viterbo adjunction, smoothness, or the geometric comparison.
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
