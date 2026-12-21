"""Finite algebraic checks for the two one-center discriminants.
No Floer counts or transversality assertions are checked."""
import sympy as s
from math import gcd
u,y,x=s.symbols("u y x")
c,d,s0=2,3,7
for k,j,m,vertices,g in [
    (1,1,2,[(0,0),(2,0),(1,1),(0,1)],0),
    (2,3,5,[(0,0),(5,0),(0,3)],4)
]:
    H=lambda r,z: 1-r*z if k==1 else 1-r**3-z**2
    F=s.Poly(s.expand(u**j*H(c+(s0+y)/u,d+u)),u,y)
    support=set(F.monoms())
    assert all(v in support for v in vertices)
    # Counterclockwise edge halfspaces.
    edges=list(zip(vertices,vertices[1:]+vertices[:1]))
    assert all((b[0]-a[0])*(p[1]-a[1])-(b[1]-a[1])*(p[0]-a[0])>=0
               for a,b in edges for p in support)
    area2=sum(a[0]*b[1]-a[1]*b[0] for a,b in edges)
    boundary=sum(gcd(abs(a[0]-b[0]),abs(a[1]-b[1])) for a,b in edges)
    assert (area2-boundary+2)//2==g
    f=F.as_expr()
    assert s.expand(f.subs(u,0)+(d*(s0+y) if k==1 else (s0+y)**3))==0
    fy=s.Poly(f.subs(y,0),u)
    assert fy.degree()==m and s.gcd(fy,fy.diff()).degree()==0
    if k==1:
        assert s.gcd(s.Poly(f.subs(u,0),y),s.Poly(f.subs(u,0),y).diff()).degree()==0
    else:
        assert s.gcd(s.Poly(f.subs(u,0),y),s.Poly(f.subs(u,0),y).diff()).degree()==2
    for a in range(1,8):
        A=s0+x**a+x
        diff=s.Poly(s.expand(u**j*(H(c+(A+y)/u,d+u)-H(c+(s0+y)/u,d+u))),x,u,y)
        assert diff.as_expr().subs(x,0)==0
    print(f"k={k}: area2={area2}, boundary={boundary}, Pick genus={g}, actual genus={k-1}, missing lines={j}")
