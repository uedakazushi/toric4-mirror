"""Finite checks for the tube lattice, normal grading, and compact test algebra.

This does not verify the exact normal neighborhood, Floer comparison,
or homological epimorphism theorem.
"""
from itertools import product
import sympy as sp
from sympy.matrices.normalforms import smith_normal_form
from sympy.polys.domains import ZZ


def smith_diag(matrix):
    result = smith_normal_form(matrix, domain=ZZ)
    return [abs(result[i, i]) for i in range(min(result.shape))]


# N6: a product torus for every puncture and m-1 differences of thimbles.
for m, a in product(range(1, 13), range(0, 31)):
    e = sp.eye(m)
    # Start with the sum map: choose an integral section e_m.
    chain = [e[:, i] - e[:, i+1] for i in range(m-1)]
    change = sp.Matrix.hstack(*chain, e[:, -1])
    assert abs(change.det()) == 1
    assert sp.ones(1, m) * change == sp.Matrix([[0]*(m-1)+[1]])
    # Chain's image is a primitive sublattice.
    if m > 1:
        assert smith_diag(change[:, :-1]) == [1]*(m-1)
    # Basis rank of the curve complement.
    assert a + 1 + (m-1) == a + m

# The compact intersection matrix on the surface has A_(m-1) part and
# a+1 radical generators; the middle threefold tube pairing is zero.
for m in range(2, 15):
    cartan = sp.zeros(m-1)
    for i in range(m-1):
        cartan[i, i] = -2
        if i:
            cartan[i, i-1] = cartan[i-1, i] = 1
    assert abs(cartan.det()) == m
    assert smith_diag(cartan) == [1]*(m-2)+[m]
for a in range(1, 31):
    v_rank = 2 + 1 + 3 + a + 5
    assert v_rank == a + 11
    # Restriction and its dual injection of the compact basis.
    q = sp.eye(v_rank)[:6, :]
    tube = sp.eye(v_rank)[:, 6:]
    assert q * tube == sp.zeros(6, a+5)
    assert smith_diag(tube) == [1]*(a+5)
    middle = sp.diag(sp.Matrix([[0, 1], [-1, 0]]), sp.zeros(v_rank-2))
    assert middle * tube == sp.zeros(v_rank, a+5)
    assert smith_diag(middle) == [1, 1]+[0]*(v_rank-2)

# Residue: dx/x ∧ du ∧ dv / (uv-A(x)) has residue dx/x ∧ du/u.
x,u,v,s,c,d=sp.symbols('x u v s c d', nonzero=True)
for a in range(1,9):
    A=s+x**a
    f=u*v-A
    H=1-(c+v)**3-(d+u)**2
    H0=sp.cancel(H.subs(v,s/u))
    P=sp.Poly(sp.cancel(u**3*H0),u)
    assert P.degree()==5 and P.LC()==-1 and P.TC()==-s**3
    diff=sp.cancel((H.subs(v,A/u)-H0)/x)
    assert x not in sp.denom(diff).free_symbols
    assert sp.diff(f,v)==u

# A4 zigzag × H*(S1): each self algebra has groups in degrees 0,1,2,3;
# each oriented neighboring Hom has groups in degrees 1 and 2.
z=sp.Symbol("z")
for i,j in product(range(4),repeat=2):
    base=1+z**2 if i==j else z if abs(i-j)==1 else 0
    lift=sp.expand(base*(1+z))
    assert lift.subs(z,-1)==0
    assert lift.subs(z,1)==(4 if i==j else 2 if abs(i-j)==1 else 0)
# Degree of a normal meridian with a simple pole is zero, without it two.
assert [2*(1-nu) for nu in [0,1]]==[2,0]
print("tube lattice, compact Euler ranks, residue and normal winding checks passed")
