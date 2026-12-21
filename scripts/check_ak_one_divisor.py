"""Finite checks for the one-divisor families of the log CY monograph.

Checks generic examples of discriminants, product of roots, the integral
translation lattice and its Smith factors, and the two boundary charge blocks.
These are arithmetic checks, not a proof of the smooth compactifications or
of the braid/Floer comparisons. Requires Python 3 and SymPy.
"""
from itertools import combinations
from math import gcd
from sympy import Matrix, Poly, QQ, ZZ, Rational, discriminant, gcd as pgcd, symbols
from sympy.matrices.normalforms import smith_normal_form

u,s,x,c,d = symbols('u s x c d')
for k,q,j,poly in [(1,2,1,u-(c*u+s)*(u+d)),
                   (2,5,3,u**3-(c*u+s)**3-u**3*(u+d)**2)]:
    P=Poly(poly,u)
    assert P.degree()==q
    assert P.TC() == -(d*s if k==1 else s**3)
    assert P.LC() == (-c if k==1 else -1)
    example=poly.subs({c:Rational(1,2), d:Rational(1,3)})
    disc=Poly(discriminant(example,u),s,domain=QQ)
    # At s=0, several centers can approach u=0; the covering of E is unramified.
    v=min(m[0] for m, coeff in disc.terms())
    reduced=disc.exquo(Poly(s**v,s,domain=QQ))
    assert v==j*(j-1)
    assert reduced.degree()==(2 if k==1 else 6)
    assert pgcd(reduced,reduced.diff()).degree()==0
    assert reduced.eval(0)!=0 and reduced.eval(1)!=0
    print(f'A{k}: degree {q}, zero cluster {j}, {reduced.degree()} distinct finite branch values')
    for a in range(1,31):
        # Full translation lattice represented by coordinate vectors modulo the
        # all-ones vector in each row. Differences of conjugates of the pure
        # s=0 monodromy give the root lattices. Check with no quotient shortcut.
        n=a+q
        def basis(i):
            return Matrix([int(t==i) for t in range(n)])
        cols=[sum((basis(i) for i in range(a)), Matrix.zeros(n,1)),
              sum((basis(i) for i in range(a,n)), Matrix.zeros(n,1))]
        cols += [basis(i)+sum((basis(a+l) for l in J),Matrix.zeros(n,1))
                 for i in range(a) for J in combinations(range(q),j)]
        S=smith_normal_form(Matrix.hstack(*cols),domain=ZZ)
        diag=[abs(int(S[i,i])) for i in range(n)]
        assert diag==[1]*(n-1)+[gcd(a,q)]
        # Root lattice A_{m-1}: Gram determinant m, all other Smith factors 1.
        for m in [a,q]:
            if m==1: continue
            G=Matrix(m-1,m-1,lambda i,j: -2 if i==j else (1 if abs(i-j)==1 else 0))
            assert abs(G.det())==m
        if a in [1,2,5,10,30]:
            print(f'  a={a:2}: index {diag[-1]}, boundary order {a*q//gcd(a,q)}')
print('one-divisor arithmetic checks passed')

# Cyclic representatives R=(rotation by 1/a, rotation by 3/5).
# Enumerate the stabilizers and fixed-point Euler contributions; this does not
# check the geometric deformation to R or its Fukaya action.
for a in range(1, 101):
    d = gcd(a, 5)
    ell = a * 5 // d
    s_x = [b for b in range(ell) if b % a == 0]
    s_u = [b for b in range(ell) if (3*b) % 5 == 0]
    assert len(s_x) == 5//d and len(s_u) == a//d
    assert set(s_x) & set(s_u) == {0}
    assert (a*len(s_x) + 5*len(s_u)) == 2*ell
    assert 2 + len(s_x)-1 + len(s_u)-1 == (a+5)//d
    assert (len(s_x)==len(s_u)==1) == (a==5)
# The two axis vectors are primitive in N'=Z^2+Z(1,3)/5.
assert all((i % 5 != 0 and (3*i) % 5 != 0) for i in range(1,5))
# In basis ((1,3)/5, (0,1)), the axis columns are (5,-3),(0,1).
assert Matrix([[5,0],[-3,1]]).det() == 5
print('Cyclic representatives, stabilizers, Euler numbers and quotient lattice: OK (a=1..100)')
