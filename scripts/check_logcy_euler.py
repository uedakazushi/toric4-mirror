"""Euler chars of generic minimal-weight boundary complements. Python 3 + sympy."""
from itertools import combinations, product
from math import comb, factorial
from sympy import symbols, Poly, expand

def compositions(d,c):
    if c==1:
        if d>=1: yield (d,)
        return
    for a in range(1,d-c+2):
        for rest in compositions(d-a,c-1): yield (a,*rest)

def chi_quadric_ci(n,degs):
    # smooth projective CI degrees 2,*degs in P^{n+1}; dimension n-len(degs)
    from sympy import Symbol, series
    t=Symbol('t')
    ds=(2,*degs); m=n+1-len(ds)
    if m<0: return 0
    f=(1+t)**(n+2)
    for d in ds: f=f/(1+d*t)
    ans=series(f,t,0,m+1).removeO().expand().coeff(t,m)
    for d in ds: ans*=d
    return int(ans)

def chi_quadric(n,ds):
    # inclusion-exclusion with infinity, degree 1
    ds=(1,*ds); return sum((-1)**i*chi_quadric_ci(n,sub)
                          for i in range(len(ds)+1) for sub in combinations(ds,i))

types={2:(0,0,1),3:(0,1,0),5:(0,1,1),6:(1,0,0),8:(1,0,1)}
def chi_torus_ci(d,r,ds):
    c=len(ds)
    if d<c: return 0
    x=symbols('x:'+str(c))
    p,q,s=[sum(types[deg][i]*v for v,deg in zip(x,ds)) for i in range(3)]
    # normalized Minkowski sum volume of Newton polytopes in the coordinate torus
    if r: vol=d*s*(2*p+q)**(d-1)+(3*(2*p+q)**d-q**d)/2
    else: vol=(2*p+q)**d
    f=Poly(expand(vol),*x)
    out=0
    for a in compositions(d,c):
        coef=f.coeff_monomial(a)
        for ai in a: coef*=factorial(ai)
        out+=coef/factorial(d)
    return (-1)**(d-c)*out

def chi_a2(n,ds):
    # sum over coordinate tori (z_i != 0 for b indices, r != 0 if r=1)
    return sum((-1)**i*comb(n,b)*chi_torus_ci(b+r,r,(6,*sub))
                   for i in range(len(ds)+1) for sub in combinations(ds,i)
                   for b in range(n+1) for r in range(2))

if __name__=='__main__':
    a1={3:[((2,),-8),((1,1),-4)],4:[((3,),62),((2,1),18),((1,1,1),8)]}
    a2={3:[((5,),-8),((3,2),-6)],4:[((8,),51),((6,2),27),((5,3),16),((3,3,2),12)]}
    for typ, data, fun in [('A1',a1,chi_quadric),('A2',a2,chi_a2)]:
        for n,rows in data.items():
            for ds,expected in rows:
                got=fun(n,ds)
                print(typ,n,ds,got)
                assert got==expected,(typ,n,ds,got,expected)
    # Independent normalized volume check for the pyramid in Theorem 7
    # using signed determinants of two tetrahedra over a diagonal of its base.
    from sympy import Matrix
    for d in (2, 3):
        for N in range(1, 21):
            vertices = [(0, 0, 0), (d, 0, 0), (N, 0, 1), (0, 0, 1), (0, 1, 1)]
            def tet(i, j, k):
                return abs(int(Matrix([vertices[i], vertices[j], vertices[k]]).det()))
            volume = tet(1, 2, 4) + tet(2, 3, 4)
            assert volume == d + N
    print("40 pyramid normalized-volume checks passed")
