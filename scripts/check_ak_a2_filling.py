"""Finite checks for vertex-deletion/cyclic localization. Not Floer proof."""
from itertools import product, combinations
from collections import defaultdict
from fractions import Fraction

weights=((1,0),(0,1),(-1,-1))

def vertices(p,q):
    return list(product(range(p),range(q)))

def graph(p,q,I):
    I=set(I)
    def advance(g,k):
        w=weights[k]
        return ((g[0]+w[0])%p,(g[1]+w[1])%q)
    A={(g,k):advance(g,k) for g in I for k in range(3)
       if advance(g,k) in I}
    def tpath(g,ks):
        word=[]
        for k in ks:
            a=(g,k)
            if a not in A:
                return None
            word.append(a)
            g=A[a]
        return tuple(word)
    W=defaultdict(int)
    for g in I:
        for ks,sgn in [((2,0,1),1),((2,1,0),-1)]:
            path=tpath(g,ks)
            if path is not None:
                W[path]+=sgn
    deg={a:2*((weights[a[1]][0]+a[0][0]-h[0])//p+
              (weights[a[1]][1]+a[0][1]-h[1])//q) for a,h in A.items()}
    for path in W:
        assert sum(deg[a] for a in path)==0
    # Derivatives of W, checking the cyclic identity sum [a, d a*]=0.
    deriv={a:defaultdict(int) for a in A}
    for w,k in W.items():
        for i,a in enumerate(w):
            deriv[a][w[i+1:]+w[:i]]+=k
    for g in I:
        coeff=defaultdict(int)
        for a,h in A.items():
            for path,k in deriv[a].items():
                if a[0]==g:
                    coeff[(a,)+path]+=k
                if h==g:
                    coeff[path+(a,)]-=k
        assert not any(coeff.values())
    # Nilpotence of t: any missing vertex is reached using <=p-1 copies
    # of z1 and <=q-1 copies of z2, each used at most N in t^N.
    absent=set(vertices(p,q))-I
    if absent:
        h=min(absent)
        for g in I:
            i,j=(h[0]-g[0])%p,(h[1]-g[1])%q
            assert max(i,j)<=max(p-1,q-1)
            assert tpath(g,(0,)*i+(1,)*j) is None
    return A,W,deg

for p,q in product(range(2,8),repeat=2):
    V=vertices(p,q)
    I={(i,j) for i,j in V if i<p-1 and j<q-1}
    A,W,deg=graph(p,q,I)
    squares=(p-2)*(q-2)
    assert len(A)==(p-2)*(q-1)+(q-2)*(p-1)+squares
    assert len(W)==2*squares
    assert all(d==0 for d in deg.values())
V=vertices(2,3)
for n in range(1,7):
    for I in combinations(V,n):
        graph(2,3,I)
A,W,deg=graph(2,3,{(0,j) for j in range(3)})
assert len(A)==3 and not W and sorted(deg.values())==[0,0,2]
A,W,deg=graph(2,3,{(0,0),(0,1)})
assert len(A)==1 and not W and list(deg.values())==[0]
# All 15 pairs: 3 vertical double arrows, 12 single arrows.
counts=defaultdict(int)
for I in combinations(V,2):
    A,W,_=graph(2,3,I)
    counts[len(A)]+=1
assert dict(counts)=={1:12,2:3}

# Exact rational checks of the sign estimates on the positive-real-v edge.
for i in range(1,2001):
    s=Fraction(i,100)
    assert -6*s*s+2*s-2/s**3<0
    if s>1:
        assert 6*s*s+2*s-2/s**3>0
        assert abs(2*s-2/s**3)/(3*s*s)<2
    assert 12*s+2+6/s**4>0  # second derivative on v^3 negative
# Relative Betti differences for two stages.
M,N,J=(1,0,0,2),(1,1,0,3),(1,2,1,6)
assert tuple(j-n for j,n in zip(J,N))==(0,1,1,3)
assert tuple(n-m for n,m in zip(N,M))==(0,1,0,1)
print("McKay deletion, cyclic derivatives, degree and Hessian inequalities: OK.")
