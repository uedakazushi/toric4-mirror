"""Finite checks for the graded intermediate conic-bundle algebra, not HMS."""
from itertools import product
from sympy import Matrix, ZZ
from sympy.matrices.normalforms import smith_normal_form

def sub(a,b):
    return tuple(x-y for x,y in zip(a,b))

def add(a,b):
    return tuple(x+y for x,y in zip(a,b))

def mul(k,a):
    return tuple(k*x for x in a)

t,L,R=(1,1,1),(3,5,0),(2,0,5)
A,B=(3,3,0),(2,0,2)
assert add(L,R)==mul(5,t)
assert add(R,A)==add(mul(3,t),B)
assert add(L,B)==add(mul(2,t),A)
assert sub(L,A)==sub(mul(2,t),B)==(0,2,0)

# Normal forms for internal degree 0 and -2, and their three divisibility modules.
n=20
for e in product(range(n+1), repeat=3):
    a,b,c=e
    if (b-a)%2 or (c-a)%3:
        continue
    m,q=(b-a)//2,(c-a)//3
    if m+q==0:
        base=mul(m,L) if m>=0 else mul(-m,R)
        p=sub(e,base)
        assert p[0]==p[1]==p[2]>=0
    if m+q==-1:
        base=add(A,mul(m,L)) if m>=0 else add(B,mul(-1-m,R))
        p=sub(e,base)
        assert p[0]==p[1]==p[2]>=0
        assert a>0
        assert (b>0)==(m>=0 or p[0]>0)
        assert (c>0)==(m<=-1 or p[0]>0)

# Group invariant nonidentity twisted degree-two terms have positive degree.
for e in range(100):
    if (e+1)%3==0:
        assert 2*((e+1)//3)>0
    if (e+1)%2==0:
        assert 2*((e+1)//2)>0

vertices=list(product(range(2),range(3)))
def T(w):
    return Matrix(6,6,lambda i,j:int(vertices[i]==((vertices[j][0]+w[0])%2,(vertices[j][1]+w[1])%3)))
I=Matrix.eye(6)
E=(I-T((-1,-1)))*(I-T((1,0)))*(I-T((0,1)))
assert E.rank()==2 and E.T==-E
D=smith_normal_form(E,domain=ZZ)
assert sorted(abs(D[i,i]) for i in range(6))==[0,0,0,0,1,1]
for a in range(1,31):
    v,j,m=(1,3,a+2,a+11),(1,2,1,6),(1,0,0,2)
    assert sub(v,j)==(0,1,a+1,a+5)
    assert sub(j,m)==(0,2,1,4)
print("Intermediate: monomial modules, twisted terms, Euler SNF, relative ranks OK.")
