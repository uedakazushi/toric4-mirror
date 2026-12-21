"""Checks of the equations, Newton data and local Morse/degree bookkeeping.
The Weinstein gluing and Floer-to-coherent comparison are not tested here."""
import sympy as S
from math import gcd
v,y,x,e=S.symbols('v y x e')
c,d,s0=2,3,7
h=v**2*(1-(c+v)**3)
s=s0+d*v
f=h+e-(y+s)**2
poly=S.Poly(f,v,y)
verts=[(0,0),(5,0),(0,2)]
edges=list(zip(verts,verts[1:]+verts[:1]))
assert all(p in poly.monoms() for p in verts)
assert all((b[0]-a[0])*(p[1]-a[1])-(b[1]-a[1])*(p[0]-a[0])>=0
           for a,b in edges for p in poly.monoms())
area2=sum(a[0]*b[1]-a[1]*b[0] for a,b in edges)
boundary=sum(gcd(abs(a[0]-b[0]),abs(a[1]-b[1])) for a,b in edges)
assert (area2,boundary,(area2-boundary+2)//2)==(10,8,2)
assert S.factor(h/v**2).subs(v,0)!=0
assert S.gcd(S.Poly(f.subs({v:0,e:0}),y),S.Poly(f.subs({v:0,e:0}),y).diff()).degree()==1
for ep in [S.Rational(1,100),S.Rational(-1,100),S.Rational(1,10000)]:
    he=S.Poly(h+ep,v)
    assert S.gcd(he,he.diff()).degree()==0
    assert S.gcd(S.Poly(f.subs({y:0,e:ep}),v),S.Poly(f.subs({y:0,e:ep}),v).diff()).degree()==0
    assert S.gcd(he,S.Poly(s,v)).degree()==0
    vals=S.nroots(he,maxsteps=100)
    small=[complex(q) for q in vals if abs(complex(q))<0.1]
    assert len(small)==2
    for q in small:
        # quadratic form on one complex coordinate has eigenvalues 1 +/- 2|C|
        C=(q.conjugate()-1/q)/complex(S.diff(h,v).subs(v,q))
        assert 1-2*abs(C)<0<1+2*abs(C)
for a in range(1,20):
    A=s0+x+x**a
    diff=S.expand((d*v+A+y)**2-(d*v+s0+y)**2)
    assert diff.subs(x,0)==0
# Higher operation degree restrictions (strict units omitted).
for l in range(20):
    for s_count in range(20):
        if 2*l+s_count>=3:
            assert l+2*s_count+2 not in (0,3)
        if 2*l+1+s_count>=3:
            assert l+2*s_count+2!=1 and l+2*s_count+3!=2
print('Third chart: (area2, boundary, Pick genus)=(10,8,2); node, two roots, Hessians, coordinate changes, and A2 degrees OK.')

# Smith normal form of the ten origin-character Euler pairing.
from sympy.matrices.normalforms import smith_normal_form
X=S.zeros(5); Y=S.zeros(2)
for i in range(5): X[(i+1)%5,i]=1
for j in range(2): Y[(j+1)%2,j]=1
M=S.kronecker_product(X.T-X,S.eye(2)-Y)
D=smith_normal_form(M,domain=S.ZZ)
assert M+M.T==S.zeros(10)
assert sorted(abs(int(D[i,i])) for i in range(10))==[0]*6+[1]*4
print('Ten-character Euler matrix: skew, Smith = (1,1,1,1,0,...,0).')
