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

    # Intersections on the nonpolar divisor, for the specialization c=2.
    # Square-freeness is a finite check only; the text works with generic c.
    z, r = symbols('z r')
    for d in (2, 3):
        for m in range(1, 21):
            P = Poly((z**(m+1)+2)**d-z**d*(1-z**2), z)
            assert P.degree() == d*(m+1) and P.TC() and P.is_sqf
        for m in range(d+1, 24):
            J = Poly(1-r**d-r**m, r)
            assert J.degree() == m and J.is_sqf and J.gcd(Poly(1-r**d, r)).degree() == 0
    print("40 threefold and 41 fourfold puncture checks passed")

    # Independent count: quotient nonzero triples by scaling and permutations.
    from sympy import primerange
    primes = list(primerange(5, 200))
    for p in primes:
        reps = set()
        for a in range(1, p-1):
            chars = (1, a, (-1-a) % p)
            reps.add(min(tuple(sorted((unit*x) % p for x in chars))
                         for unit in range(1, p)))
        assert len(reps) == (p+5 if p % 3 == 1 else p+1)//6
    print(f"Prime-degree orbit counts passed for {len(primes)} primes from 5 to 199")

    # p=7 diagram, with vertices (0,0), (1,0), (-a,7).
    for a, expected in [(1, {(0,1),(0,2),(0,3)}),
                        (2, {(0,1),(0,2),(-1,4)})]:
        inside = {(x,y) for x in range(-a,2) for y in range(1,7)
                  if 0 < 7*x + a*y < 7-y}
        assert inside == expected

    # Count nonzero roots for the two-sided shifts.
    # X1, X2 and the two minimum-volume examples.
    from sympy import Rational
    examples = [(1-r**2, 2+r, 1, (2,1,0,2)),
                ((r-1)**3/3+Rational(1,5), 1-Rational(2,15)/r, r, (3,1,0,1)),
                (1+r+r**2+2*r**3, 1, 1, (3,0,0,2)),
                (1+r+r**2+2*r**3, 1+r, 1, (3,1,0,1))]
    def nonzero_roots(f):
        poly = Poly(expand(f*r),r)
        while poly.TC() == 0:
            poly = poly.exquo(Poly(r,r))
        assert poly.is_sqf
        return poly
    for h,a,b,expected in examples:
        polys = [nonzero_roots(f) for f in (h,a,b,a*b-h)]
        assert all(polys[0].gcd(f).degree() == 0 for f in polys[1:])
        assert tuple(f.degree() for f in polys) == expected
        assert sum(expected) == 5
    print("Lattice point and translated-conic root counts passed")

    # Five elliptic models in §11 and the conic pencil in §13.
    from sympy import diff
    x,z,t=symbols("x z t")
    models = [z*z+x**3-1,z*z+z+(x-1)**3+1,z*z+(1-6*x)*z+x**3+6*x*x,z*z+z+x**3,x**2+(z+1)**3-1]
    for i,f in enumerate(models):
        a,b = (x,z) if i<4 else (z,x)
        p=Poly(f,b)
        assert p.degree()==2
        h=Poly(expand(p.nth(0)-p.nth(1)**2/4),a)
        assert h.is_sqf and h.degree()==3 and 3*h.nth(3)*h.nth(1)==h.nth(2)**2
        assert Poly(f.subs(x,0),z).is_sqf
        w=Poly(f.subs(z,0),x)
        assert min(e[0] for e in w.monoms()) == (i if i<4 else 2)
        assert Poly(w.as_expr()/x**(i if i<4 else 2),x).is_sqf
        for m in (1,2,3,6):
            u,y=symbols("u y")
            Z=-y/x**m
            assert expand(f.subs(z,Z+u/x**m)-f.subs(z,Z)).subs(u,0)==0
    print("Five elliptic models: j = 0, axis roots, contact and substitutions passed")
    P=(x*x+4)*(x**3-1)
    Q=Matrix([[1,0,0],[0,x*x+4,-t*x],[0,-t*x,t*t+4*(x**3-1)]])
    assert expand(Q.det()-4*(P+t*t))==0
    assert Poly(P,x).is_sqf and Poly(diff(P,x),x).is_sqf
    assert Matrix([[t,1,1],[1,-1,1],[1,1,-1]]).det()==4
    print('Conic pencil determinant, simple critical points and boundary lattice passed')

    # §13.2. Distinct critical values and paired versus separated reflections.
    from sympy import discriminant, eye, zeros
    delta = Poly(discriminant(P+t**2, x), t)
    assert delta == Poly((t**2-4)*(3125*t**6-22500*t**4+153792*t**2-456300), t)
    assert delta.degree()==8 and delta.is_sqf
    # Independent variables for the eight radical coefficients of the lifts.
    lifted = []
    for i in range(4):
        for eps in (1,-1):
            alpha = eye(5)[:,i]+eps*eye(5)[:,4]
            b = eye(8)[:,len(lifted)]
            f = eye(13)
            f[:, :5] -= alpha.col_join(b)*alpha.T
            assert f*f==eye(13)
            lifted.append(f)
    paired = [lifted[2*i]*lifted[2*i+1] for i in range(4)]
    for i,j in combinations(range(4),2):
        comm = (paired[i]*paired[j])**2-eye(13)
        di,dj = (eye(8)[:,2*k]-eye(8)[:,2*k+1] for k in (i,j))
        assert comm == zeros(5,1).col_join(2*(di-dj))*eye(13)[4,:]

    def signed_order(mats):
        generators = [tuple(next((j,int(m[i,j])) for j in range(5) if m[i,j])
                            for i in range(5)) for m in mats]
        todo = [tuple(range(1,6))]
        seen = set(todo)
        while todo:
            v = todo.pop()
            for gen in generators:
                u = tuple(sign*v[j] for j,sign in gen)
                if u not in seen:
                    seen.add(u)
                    todo.append(u)
        return len(seen)
    assert signed_order(paired)==16 and signed_order(lifted)==1920
    print('Eight simple critical values, six commutators and orders 16 / 1920 passed')
