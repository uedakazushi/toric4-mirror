"""toric4-mirror v0.17, 2026-12-20.  Python 3 + SymPy.  Exact identities only."""
import sympy as s
r, q, y, A, B, k = s.symbols("r q y A B k")
t, w = 1 + q + A/r, r + r**2*y
f = 1 + B*r + q/r + y*t
h = A + r - r**2 - B*r**3
assert s.cancel(r**2*f - t*w + h) == 0
assert s.expand(3*h.subs({A:-s.S.One/3, B:-s.S.One/3})-(r-1)**3)==0
assert s.discriminant(h,r) == 1+4*A+4*B+18*A*B-27*A**2*B**2
assert s.cancel(h.subs({A:(r*r-2*r)/3, B:(1-2*r)/(3*r*r)}))==0
ratio = r**2*(1+B*r)/(r+A)
for z, primitive in [(A,1+A/r), (B,1+B*r)]:
    assert s.cancel(z*s.diff(ratio,z)/ratio-r*s.diff(primitive,r)/primitive)==0
print("Cubic, cusp, discriminant, double roots and two logarithmic derivatives OK")

I=s.eye(5)
a,b,d,e,c=I.columnspace()
G=s.diag(s.Matrix([[2,1],[1,2]]),s.zeros(3))
ta=I+d*a.T+c*d.T
tb=I+e*b.T+c*e.T
assert ta*tb==tb*ta
def reflection(v):
    assert (v.T*G*v)[0]==2
    return I-v*v.T*G
def orbit(v,z,j):
    return v+j*z+j*(j-1)*c/2
for T,v,z,other in [(ta,a,d,b),(tb,b,e,a)]:
    assert T.T*G*T==G and T*other==other
    assert (T*orbit(v,z,k)-orbit(v,z,k+1)).applyfunc(s.expand)==s.zeros(5,1)
    assert reflection(T*v)*reflection(v)==I+z*v.T*G
    assert reflection(T**2*v)*reflection(v)==I+(2*z+c)*v.T*G
    assert (T-I)**2*v==c
assert (reflection(a)*reflection(b))**3==I
assert abs(s.Matrix.hstack(a,b,ta*a,tb*b,ta**2*a).det())==1
print("Integral torus class, intersection form, shifts and reflection products OK")

# Test the additional braid relation against a representation of the three old relations.
M=s.Matrix([[2,-1,-1,-2],[-1,2,-2,-1],[-1,-2,2,-2],[-2,-1,-2,2]])
g1,g2,g3,g4=[s.eye(4)-v*v.T*M for v in s.eye(4).columnspace()]
for x,z in [(g1,g2),(g1,g3),(g2,g4)]:
    assert x*z*x==z*x*z
x,z=g1*g3*g1,g2*g4*g2
assert x*z*x!=z*x*z and (x*z).trace()==49
print("Independence of the extra braid relation from the original three OK")


# Regular unimodular subdivision, nonsimplicial face and the two circuits.
from itertools import combinations
from collections import Counter
V = s.Matrix([[*v,1] for v in [(0,0,0),(1,0,0),(0,1,-1),(0,1,0),(0,0,1),(1,-1,-1)]])
heights = s.Matrix([0,0,1,0,1,0])
lower, dependent = {}, []
for indices in combinations(range(6),4):
    D = V[indices,:]
    key = ''.join(str(i+1) for i in indices)
    if not D.det():
        dependent.append(key)
        continue
    dif = heights-V*D.inv()*heights[indices,:]
    if min(dif) >= 0:
        assert abs(D.det()) == 1
        lower[key] = tuple(u for u in dif if u)
assert dependent == ['1345']
assert lower == {'1245':(2,1),'1246':(1,1),'1256':(3,1),'1346':(1,2),'2346':(1,3)}
for deg in [(-2,-1,0,1,1,1),(1,1,1,-2,0,-1)]:
    assert V.T*s.Matrix(deg) == s.zeros(4,1)
assert s.cancel(f.xreplace({r:1/r,q:q/r,y:1/y,A:B,B:A}) - f/y) == 0
print("Lower hull, face discriminant support, degrees and family involution OK")

# Phase lifts and facet test for the conditional wrapped calculation.
phase_data = [
    ((0,0),(0,12,6),(0,0,14,12,14,14)),
    ((0,1),(0,0,0),(0,0,8,0,8,0)),
    ((0,2),(2,-12,-6),(0,2,2,-12,2,-12)),
    ((1,1),(-6,4,-14),(0,-6,-6,4,-6,4)),
    ((1,2),(0,-4,-18),(0,0,-10,-4,-10,-10))]
winding = V[:,2]
assert list(winding)==[0,0,-1,0,1,-1] and max(winding)-min(winding)==2
for (p0,q0),theta,expected in phase_data:
    phases = V[:,:3]*s.Matrix(theta)+s.Matrix([0,0,8,0,8,0])
    phases -= 32*s.Matrix([0,0,p0,0,0,q0-1])
    assert tuple(phases)==expected and max(phases)-min(phases)<16
    for (p1,q1),_,_ in phase_data:
        weights = 3*winding+s.Matrix([0,0,p1-p0,0,0,q1-q0])
        assert max(weights)==weights[4] and list(weights).count(weights[4])==1
facets = set()
for triple in combinations(range(6),3):
    face_test = V * V[triple,:].nullspace()[0]
    if min(face_test)>=0 or max(face_test)<=0:
        facets.add(''.join(str(j+1) for j,x in enumerate(face_test) if not x))
triangles={'136','156','234','236','245','256'}
assert facets==triangles|{'1345'}
edges={ij for tri in triangles for ij in combinations(tri,2)}
assert len(edges)==11
for i0,j0 in edges:
    assert s.gcd_list(list(V[int(i0)-1,:3]-V[int(j0)-1,:3]))==1
reachable={'136'}
for _ in triangles:
    reachable |= {tri for tri in triangles if any(len(set(tri)&set(u))==2 for u in reachable)}
assert reachable==triangles

# All 25 mixed phase strips.  Compare the angular maximizers with
# integer support functions by the uniform spread, including ties.
from itertools import product as cartesian_product
slopes = [tuple(map(int, V[j,:3])) for j in range(6)]
support = {}
grid = list(cartesian_product(range(-2, 3), repeat=3))
def dot3(a, b):
    return sum(x*y for x, y in zip(a,b))

def lifted_weight(i):
    p0,q0 = i
    return (0,0,p0,0,0,q0-1)

degrees = {i:(-i[1],i[1]-i[0]) for i,_,_ in phase_data}
assert set(degrees.values())=={(0,0),(-1,1),(-2,2),(-1,0),(-2,1)}
for (i,ti,si),(j,tj,sj) in cartesian_product(phase_data,repeat=2):
    d0,d1 = (b-a for a,b in zip(degrees[i],degrees[j]))
    assert min(d0,d1)>=-2 and d0+d1>=-1
    shift = tuple(b-a for a,b in zip(lifted_weight(i),lifted_weight(j)))
    drift = tuple(b-a for a,b in zip(si,sj))
    assert max(drift)-min(drift)<=28
    for m in grid:
        disp = tuple(32*x+b-a for x,a,b in zip(m,ti,tj))
        weights = tuple(dot3(a,m)+c for a,c in zip(slopes,shift))
        motion = tuple(dot3(a,disp) for a in slopes)
        assert motion==tuple(32*x+y for x,y in zip(weights,drift))
        hmax = max(weights)
        assert all(w==hmax for w,f0 in zip(weights,motion) if f0==max(motion))
        support[i,j,m] = hmax
assert len(support)==25*125
print("Tilting degree inequalities, 25 mixed phase spreads and 3125 angular maxima OK")

# The shifted primitive on the interface has constant Hamiltonian term.
# At the three ends the displacements add exactly, including their lifts.
pvec = s.Matrix(s.symbols("p1:5"))
Ncap = s.Symbol("Ncap", positive=True)
pstar = s.Matrix([0,0,0,2])
qvec = pvec - pstar
hcap = Ncap*pvec.dot(pvec)/2
assert s.expand(qvec.dot(Ncap*pvec)-hcap-
                Ncap*(qvec.dot(qvec)-pstar.dot(pstar))/2)==0
for (_,ti,_),(_,tj,_),(_,tk,_) in cartesian_product(phase_data,repeat=3):
    assert all((b-a)+(c-b)==c-a for a,b,c in zip(ti,tj,tk))
print("Shifted primitive identity and 125 lifted endpoint triples OK")

# Holomorphic strip coordinates for varying the radial function.
# Work in real variables X,Y on the upper half-plane.  Divide out
# the common factor 1/pi in both tau and beta.
Xh,Yh = s.symbols("Xh Yh", real=True)
D0,D1 = Xh**2+Yh**2,(Xh-1)**2+Yh**2
tau = -s.log(D0*D1)/2
beta_x,beta_y = Yh/D0+Yh/D1,-Xh/D0-(Xh-1)/D1
assert s.cancel(s.diff(tau,Xh)-beta_y)==0
assert s.cancel(s.diff(tau,Yh)+beta_x)==0
assert s.cancel(s.diff(beta_y,Xh)-s.diff(beta_x,Yh))==0
assert beta_x.subs(Yh,0)==0
assert s.cancel(beta_x**2+beta_y**2-((2*Xh-1)**2+4*Yh**2)/(D0*D1))==0
# Check the nondegenerate base point and the rectangular face discriminant.
assert s.discriminant(h,r).subs({A:s.I,B:s.I})==-44+8*s.I
assert s.cancel((1+B*r).subs(r,-A)-(1-A*B))==0
print("Harmonic time, closed boundary form, curvature factor, parameter base point OK")

# Boundary apex 5. The rational map is used only to choose an inner product.
ordering = [0,5,3,1,2]
star = V[ordering,:3]-s.ones(5,1)*V[4,:3]
metric_rows = s.Matrix([[-2,0,1],[-4,12,6],[2,0,2],[2,12,6],[0,0,3]])
metric_map = star[:3,:].inv()*metric_rows[:3,:]
assert metric_map.det() and star*metric_map==metric_rows
levels = s.Matrix([1,7,1,7,1])
assert levels==s.ones(5,1)+star*s.Matrix([6,0,0])
maximal = [(0,1,4),(1,3,4),(2,3,4)]
assert [abs(star[face,:].det()) for face in maximal]==[1,3,1]
faces = {face for cone in maximal for size in (1,2,3) for face in combinations(cone,size)}
assert len(faces)==15
coeffs,slacks=[],[]
for face in faces:
    Aface=metric_rows[face,:]
    weights=(Aface*Aface.T).inv()*levels[list(face),:]
    gaps=levels-metric_rows*Aface.T*weights
    coeffs.extend(weights)
    slacks.extend(gaps[j] for j in range(5) if j not in face)
assert min(coeffs)==s.Rational(5,432) and min(slacks)==s.Rational(1,19)
print("Five phase lifts, primitive edges and 15 face inequalities at boundary apex 5 OK")

# The scalar obstruction for a functional h=(h(alpha),h(beta)) is the
# sum of the two entries modulo 3. Compute the indices inside (Q*)^3.
C = G[:2,:2]
assert abs(C.det()) == 3
assert (s.Matrix([[1,1]])*C) == s.Matrix([[3,3]])
K = s.BlockMatrix([[s.eye(2),s.zeros(2),s.zeros(2)],
                   [s.eye(2),C,s.zeros(2)],[s.zeros(2),s.zeros(2),s.eye(2)]]).as_explicit()
N = s.diag(C,C,C)
assert abs(K.det()) == 3 and abs((K.inv()*N).det()) == 9
assert all(x.is_integer for x in K.inv()*N)
assert s.Matrix([[-1,1],[1,0]]).det() == -1
face = I+(d+e)*a.T
assert ta*face*ta.inv()*face.inv() == I+c*a.T
for T,wa,wb in [(ta,1,0),(tb,0,1),(face,0,0)]:
    assert (sum(T[3,:2])-sum(T[2,:2])-2*wa-wb) % 3 == 0
print("Relative small loops, face commutator and full lattice indices OK")

# Coefficients of the rational functions in both coordinate charts.
u0,u3,v1,v2 = (1,0,-1),(1,1,0),(1,0,0),(1,1,-1)
def add(*args):
    return tuple(map(sum,zip(*args)))
def scale(k,x):
    return tuple(k*i for i in x)
def swap(x):
    i,j,l = x
    return -i,j-i,-l
assert add(u0,u3) == add(v1,v2)
assert abs(s.Matrix([u0,u3,v1]).det()) == 1
assert [swap(x) for x in [u0,u3]] == [scale(-1,v2),scale(-1,v1)]
def deck(n,p1,p2,o1,o2):
    D = Counter()
    for i,j in [(0,0),(1,0),(0,1),(1,1)]:
        degree = n-i-2*j
        for x in range(degree+1):
            for z in range(degree-x+1):
                g = add(scale(x,p1),scale(z,p2),scale(i,o1),scale(j,o2))
                D[g] += (-1)**(i+j)
    return D
for n in range(1,26):
    D = deck(n,u0,u3,v1,v2)
    E = deck(n,*map(swap,[u0,u3,v1,v2]))
    assert {swap(g):j for g,j in D.items()} == E
    assert sum(D.values()) == 2
    assert sum(map(abs,D.values())) == 2*n*n+2
    assert all((i-j+l==0) == (m>0) for (i,j,l),m in D.items())
    assert all((j+l==0) == (m>0) for (i,j,l),m in E.items())
    if n == 1:
        assert D == {(0,0,0):1,u0:1,u3:1,v1:-1}
print("Both deck character expansions, parity and l1 norms for n=1,...,25 OK")

u,v = s.symbols("u v")
for m in [2,4,6,8]:
    t0 = 1+u
    V0 = v+A*y*sum(t0**j for j in range(m))/r
    Z = [1,q*y,A*y*t0**m/r,V0,q/r,y,-t0*V0]
    assert s.cancel(sum(Z)-f.subs(B,0)+u*v) == 0
    assert s.cancel(Z[1]*Z[2]/(Z[4]*Z[5]**2) * s.cancel(Z[3]/Z[6])**m - A) == 0
    J = s.Matrix([[0,1,1,0,0,0],[-1,0,1,1,m,0],[0,0,0,0,0,1],
                  [-1,1,0,0,0,0],[0,0,1,0,0,0],[0,0,0,0,1,1]])
    assert abs(J.det()) == 1
print("Open chart, total potential and logarithmic Jacobian for m=2,4,6,8 OK")

# The two branched maps of Section 10, including the factors in the phase.
T,x,Y,z = s.symbols("T x Y z")
p4 = 27*z/(4*(1+z)**3)
p3 = -4/(27*z*(1+z)**2)
def f4(t,w,x,y):
    return 1+w+x+y-t*w/(4*x*y)
def f3(t,x,y):
    return 1+x+y-t/(27*x*y)
def f2(t,y):
    return 1+y+t/(4*y)
assert s.cancel(f4(-4*A,q/(r*y),1/y,q)-f.subs(B,0)/y) == 0
assert s.cancel(f4(T,z,x,Y)/(1+z)-f3(T*p4,x/(1+z),Y/(1+z))) == 0
assert s.cancel(f3(T,z,Y)/(1+z)-f2(T*p3,Y/(1+z))) == 0
for p,center,R in [(p4,s.Rational(1,2),(1+z)/(1-2*z)),
                   (p3,s.Rational(-1,3),-(1+z)/(1+3*z))]:
    assert p.subs(z,center) == 1 and s.diff(p,z).subs(z,center) == 0
    assert s.diff(p,z,2).subs(z,center) != 0
    assert s.cancel(p/(z*s.diff(p,z))-R) == 0
    eq = s.together(T*p-1).as_numer_denom()[0]
    discr = s.discriminant(eq,z)
    assert set(s.solve(discr,T)) == {0,1}
assert s.discriminant(s.cancel(Y*f2(T,Y)),Y) == 1-T
print("Matching projections, simple ramification and phase factors OK")

# Enumeration of allowed words of degree-one inputs on shifted vertices.
# Full torus weights, then quotient by the volume character.
from itertools import product
X1,X2,Y1,Y2 = [tuple(v) for v in s.eye(4).columnspace()]
zero=(0,)*4
minus=lambda x:scale(-1,x)
arrows=[{'x0':zero,'x1':X1,'x2':X2},{'xi':minus(add(Y1,Y2))},
        {'y0':zero,'y1':Y1,'y2':Y2},{'eta':minus(add(X1,X2))}]
neg_vol=(-1,)*4
out={(0,1):minus(Y2),(2,3):minus(X2),(1,0):add(neg_vol,Y2),(3,2):add(neg_vol,X2)}
for i in range(4):
    out[i,(i+2)%4]=arrows[1]['xi'] if i<2 else arrows[3]['eta']
def allowed(k,reduced):
    words=set()
    for i in range(4):
        end=(i+k)%4
        if (i,end) not in out:
            continue
        inputs=[arrows[(i+j)%4] for j in range(k)]
        for word in product(*inputs):
            delta=add(minus(out[i,end]),*(a[l] for a,l in zip(inputs,word)))
            if delta==zero or (reduced and len(set(delta))==1):
                words.add(" ".join(word))
    return words
for reduced in [False, True]:
    assert allowed(3,reduced)=={"xi y2 eta","eta x2 xi"}
    assert not allowed(4,reduced)
    assert allowed(5,reduced)=={"x1 xi y1 eta x2","x2 xi y1 eta x1",
                                "y1 eta x1 xi y2","y2 eta x1 xi y1"}
for k in range(6,12):
    assert not allowed(k,False)
assert len(allowed(6,True)) == 4
print("Full and volume-preserving character restrictions on low arity words OK")

# The regular torus point family: the only lattice points of the Newton
# polytope are the six rays.  Test with exact barycentric coordinates
# in the five unimodular simplices of the regular subdivision.
vertices = {tuple(V[i,:3]) for i in range(6)}
simplices = [V[[int(i)-1 for i in cone],:].T for cone in lower]
inverses = [D.inv() for D in simplices]
points = set()
for p in product(range(2), range(-1,2), range(-1,2)):
    if any(min(D*s.Matrix([*p,1])) >= 0 for D in inverses):
        points.add(p)
assert points == vertices
print("Newton polytope has exactly its six vertices as lattice points OK")

# Tangent weights for the stabilizer obstruction at toric fixed points:
# use the convention (-m,j) for the dual characters.
for cone in lower:
    ray_matrix = V[[int(i)-1 for i in cone],:]
    dual = ray_matrix.inv()
    weights = -dual[:3,:]
    assert weights.rank() == 3
    assert weights*s.ones(4,1) == s.zeros(3,1)
    assert all(weights[:,j] != s.zeros(3,1) for j in range(4))
    if cone == "1246":
        assert [tuple(weights[:,j]) for j in range(4)] == [
            (1,1,-1),(-1,0,-1),(0,-1,1),(0,0,1)]
        assert len({tuple(weights[:,j]) for j in range(4)}) == 4
# Exact support exponents H(m)-<a,m> and transition cocycle across all six charts.
vertices = [tuple(V[i,:3]) for i in range(6)]
def support(m):
    return max(sum(a[j]*m[j] for j in range(3)) for a in vertices)
def gap(a,m):
    return support(m)-sum(a[j]*m[j] for j in range(3))
ms = list(product(range(-2,3), repeat=3))
for a in vertices:
    for m in ms:
        assert gap(a,m) >= 0
        for n in [(1,0,0),(0,1,0),(0,0,1),tuple(-x for x in m)]:
            mn = tuple(m[j]+n[j] for j in range(3))
            assert gap(a,m)+gap(a,n)-gap(a,mn) == support(m)+support(n)-support(mn)
        for b in vertices:
            assert gap(a,m)-gap(b,m) == sum((b[j]-a[j])*m[j] for j in range(3))
print("Fixed point tangent weights, mixed support bound cocycle, six chart transitions OK")


# Simplex scaling and complete weight counts for point-like immersed branes.
# The positive gaps are the powers of epsilon of the two extra monomials.
for cone, gaps in lower.items():
    idx = [int(i)-1 for i in cone]
    affine = V[idx,:].inv()*heights[idx,:]
    assert all(z.is_Integer for z in affine)
    delta = heights - V*affine
    assert tuple(x for x in delta if x) == gaps
    assert all(delta[j]==0 for j in idx)
    assert all(delta[j]>0 for j in range(6) if j not in idx)
    # Ratios to the first chosen monomial are unimodular.
    ref = V[idx[0],:3]
    diffs = s.Matrix.vstack(*[V[j,:3]-ref for j in idx[1:]])
    assert abs(diffs.det()) == 1
    if cone == "1246":
        assert tuple(affine)==(0,0,0,0)
        # x2/x3 and x3 as Laurent monomials in the three ratio coordinates.
        for j, e0 in [(2,(-1,2,1)), (4,(1,-1,-1))]:
            assert diffs.T*s.Matrix(e0)==V[j,:3].T-ref.T
eps=s.symbols('eps', positive=True, real=True)
assert s.im((1+4*A+4*B+18*A*B-27*A**2*B**2).subs({A:s.I*eps,B:s.I*eps}))==8*eps
print("All five tropical simplex rescalings and coefficient path OK")

for k0, dmin in [(2,4),(3,6),(4,7)]:
    # Restrict the k normal weights to the product-one torus.
    normal = [tuple(int(i==j) for i in range(k0-1)) for j in range(k0-1)]
    normal.append((-1,)*(k0-1))
    weights0 = normal + [(0,)*(k0-1)]*(4-k0)
    weighted = Counter()
    for mask in product([0,1], repeat=4):
        weight = tuple(sum(mask[i]*weights0[i][j] for i in range(4)) for j in range(k0-1))
        weighted[sum(mask),weight] += 1
    assert sum(v for (_,w0),v in weighted.items() if any(w0))==2*dmin
    assert sum(v for (_,w0),v in weighted.items() if not any(w0))==2**(5-k0)
    if k0==4:
        assert sum(v for (deg,w0),v in weighted.items() if deg==2 and any(w0))==6
        assert all(v==1 for v in weighted.values())
        middle = [w0 for deg,w0 in weighted if deg==2]
        assert len({min(w0,tuple(-x for x in w0)) for w0 in middle})==3
# The only possible MC exponents for each pair output: alpha=beta+q*(1,1,1,1).
for alpha in product(range(5),repeat=4):
    for pair in combinations(range(4),2):
        beta = tuple(int(j in pair) for j in range(4))
        delta = tuple(a-b for a,b in zip(alpha,beta))
        weight = tuple(delta[j]-delta[3] for j in range(3))
        if not any(weight):
            assert len(set(delta))==1 and delta[0]>=0
            assert sum(alpha)==2+4*delta[0]
print("Stabilizer exterior-weight dimensions, seven double points, and MC monomials OK")

# The local-restriction valuation argument: the five simplices admit no
# nontrivial integral translation into P (the lattice-point test above
# proves that it suffices to check its six vertices).
for cone in lower:
    tau = [vertices[int(i)-1] for i in cone]
    possible = []
    for v in vertices:
        d = tuple(v[j]-tau[0][j] for j in range(3))
        if all(tuple(a[j]+d[j] for j in range(3)) in vertices for a in tau):
            possible.append(d)
    assert possible == [(0,0,0)], (cone,possible)
print("Unique integral translates of all five simplices into P OK")


# Relative filling: Jacobian, orders, and toric potential (section 22).
T, W_A, U, V = s.symbols("T W_A U V")
q_rel, y_rel = T-1-A/r, (W_A-r)/r**2
p_rel, s_rel = r*T-r-A, W_A-r
jac_rel = s.Matrix([r, q_rel, y_rel]).jacobian([r,T,W_A]).det()
assert s.cancel(jac_rel/(r*q_rel*y_rel) - 1/(p_rel*s_rel)) == 0
assert s.expand(h.subs(r,-A)-A**2*(A*B-1)) == 0
assert s.expand(r+A-h-r**2*(1+B*r)) == 0
a_rel = [(0,0,0),(1,0,0),(0,1,-1),(0,1,0),(0,0,1),(1,-1,-1)]
nu1, nu2, nu3 = (-3,-2,1), (1,0,0), (1,1,0)
def vals_rel(nu,j=0):
    return tuple(sum(x*y for x,y in zip(a,nu))+j for a in a_rel)
assert vals_rel(nu1) == (0,-3,-3,-2,1,-2)
assert vals_rel(nu2) == (0,1,0,0,0,1)
assert vals_rel(nu3) == (0,1,1,1,0,0)
assert vals_rel(nu1,3) == (3,0,0,1,4,1)
assert vals_rel(tuple(a+b for a,b in zip(nu1,nu3)),2) == (2,0,0,1,3,0)
for N in range(1,101):
    assert -min(vals_rel(tuple(N*a+b for a,b in zip(nu1,nu2)))) == 3*N
    assert -min(vals_rel(tuple(N*a+b for a,b in zip(nu1,nu3)))) == 3*N-1
z1,z2,z3,z4,z5,z6,C2,C3,Q1=s.symbols("z1 z2 z3 z4 z5 z6 C2 C3 Q1")
coords_rel=(z1,z2,z3,z4,z5,z6)
def mon_rel(nu,j,chart):
    return s.prod(coords_rel[i-1]**vals_rel(nu,j)[i-1] for i in chart)
assert mon_rel(nu2,0,[1,2,4,6]) == z2*z6
assert mon_rel(nu3,0,[1,2,4,6]) == z2*z4
assert mon_rel((-1,0,0),1,[1,2,4,6]) == z1*z4
assert mon_rel((-1,0,-1),1,[1,2,5,6]) == z1*z6
Krel=mon_rel(nu1,3,[1,2,5,6])
Jrel=mon_rel(tuple(a+b for a,b in zip(nu1,nu3)),2,[1,2,5,6])
assert Krel==z1**3*z5**4*z6
assert Jrel==z1**2*z5**3
Wrel=z2*(C2*z6+C3)+Q1*(z2*z6*Krel+Jrel)
for Z in [z1,z2,z5,z6]:
    assert s.cancel(s.diff(Wrel,Z).subs({z2:0,z5:0,z6:-C3/C2}))==0
print("Relative filling: Jacobian, boundary orders, toric weights and critical locus OK")


# The two compactifying base rays of the degree-two filling span a smooth cone.
assert tuple(i+1 for i,a in enumerate(vals_rel(nu2)) if a==0)==(1,3,4,5)
assert tuple(i+1 for i,a in enumerate(vals_rel(nu3)) if a==0)==(1,5,6)
assert set(i+1 for i,a in enumerate(vals_rel(nu2)) if a==0)&set(i+1 for i,a in enumerate(vals_rel(nu3)) if a==0)=={1,5}
assert s.Matrix(nu2).cross(s.Matrix(nu3))==s.Matrix([0,0,1])
print("Relative filling: compatible smooth cone in the normal fan OK")

# The degree-zero filling is an affine modification in the r-chart.
p0, s0=s.symbols("p0 s0")
F0=s0*(p0+A)+r*(p0+s0)+r**3+B*r**4
assert s.expand(F0-(s0+r)*(p0+A)-r*(s0-A)-r**3-B*r**4)==0
assert s.expand(F0.subs(p0,r*(T-1)-A)-r*(T*(s0+r)-h))==0
print("Relative filling: affine modification identity OK")

# Second chamber and the formal choice of coordinates in section 22.
assert s.Matrix([(*nu2,0),(*nu3,0),(*nu1,3),(0,0,0,1)]).det()==1
for i,j,k0,expected in [(0,1,0,1),(0,0,1,1),(1,1,0,0)]:
    winding=(j+k0-3*i,k0-2*i,i)
    assert winding==tuple(i*u+j*v+k0*z for u,v,z in zip(nu1,nu2,nu3))
    assert winding[0]+2*i==expected  # wind(r^2 qy)
    if i:
        assert -2*i==-2
T0,w0,GG,RR=s.symbols("T0 w0 GG RR")
unit=1+(T0*GG-RR)/w0
# Substitute C^k=R/(lambda*T^k*B) into B*(1+lambda*T^k*C^k/w).
assert s.cancel(unit*(1+RR/(unit*w0))-(1+T0*GG/w0))==0
print("Filling: disc winding identities, integral basis and normal form substitution OK")

# Cox grading, two elementary wall crossings and the polynomial Koszul lifts.
aa,bb,cc,dd,ee,ff=coords_rel
weights=s.Matrix([[-2,-1,0,1,1,1],[1,1,1,-2,0,-1],[0,2,-2,1,0,-1]])
rays=s.Matrix([(*v,1) for v in a_rel])
assert weights*rays==s.Matrix([[0]*4,[0]*4,[1,0,3,0]])
def cox_weight(m):
    return tuple(weights*s.Matrix([m.as_powers_dict()[v] for v in coords_rel]))
gw,gpw=bb*ff,bb*cc*dd
JJ,KK,ww=aa**2*dd*ee**3,aa**3*dd*ee**4*ff,s.prod(coords_rel)
assert ww*JJ==gpw*KK
for m in (gw,gpw,JJ):
    assert cox_weight(m)==(0,0,1)
assert cox_weight(KK)==cox_weight(ww)==(0,0,0)
YY,ZZ=aa*cc**3*dd**2,aa*cc*dd*ee
assert JJ*YY==ZZ**3 and cox_weight(YY)==(0,0,-4) and cox_weight(ZZ)==(0,0,-1)
surf=weights[:,[0,2,3,4]]
assert s.Matrix([[1,0,0],[1,2,0],[1,2,3]])*surf==s.Matrix(
    [[-2,0,1,1],[0,2,-3,1],[0,-4,0,1]])
assert {''.join(str(i) for i in range(1,7) if str(i) not in cone)
        for cone in lower}=={'36','35','34','25','15'}
from itertools import product
for a0,c0,d0,e0 in product([False,True],repeat=4):
    left=(c0 and (e0 or d0)) or (a0 and e0)
    mid=a0 and (c0 or e0)
    right=a0 and d0
    wall=c0 or (a0 and e0)
    assert (left,mid)==(wall and (e0 or d0),wall and a0)
    assert (mid,right)==(a0 and (c0 or e0),a0 and d0)
Q2,Q3=s.symbols("Q2 Q3")
polynomial=Q2*gw+Q3*(gpw+Q1*JJ)
for zs,hs in [((aa,bb),(Q1*Q3*aa*dd*ee**3,Q2*ff+Q3*cc*dd)),
              ((dd,ff),(Q3*bb*cc+Q1*Q3*aa**2*ee**3,Q2*bb))]:
    assert s.expand(sum(z*h0 for z,h0 in zip(zs,hs))-polynomial)==0
wt_a,wt_b,wt_c,wt_d,wt_e,wt_f=4,8,0,-6,0,-6
top_a,top_d=wt_a+wt_b-2,wt_d+wt_f-2
assert -top_a+12==-top_d-12==2
assert 2-top_a-(wt_d+wt_e+wt_f)==2-top_d-(wt_a+wt_b+wt_c)==4
print("Cox weights, A2 surface, wall strata, residual action and Koszul lifts OK")

# Exclusion of other polynomial normal forms (section 23).
# Exponent identities hold symbolically for every k, while the change of
# coordinates and the three-class determinant below are also tested on examples.
order=s.symbols("order",integer=True,positive=True)
assert 4*order-1-4*(order-1)==3
assert s.simplify(s.Matrix(vals_rel((-2,-1,1),2))+
                  (order-1)*s.Matrix(vals_rel(nu1,3))-
                  s.Matrix([3*order-1,0,0,order,4*order-1,order-1]))==s.zeros(6,1)
for kk in range(2,10):
    f_origin=-cc*dd
    L0=aa**(3*kk-1)*dd**kk*ee**(4*kk-1)
    shifted=bb+L0*sum(ff**j*f_origin**(kk-2-j) for j in range(kk-1))
    rem=(-1)**(kk-1)*JJ**kk*ZZ**(kk-1)
    assert s.expand(shifted*(ff-f_origin)+rem-(gw+gpw+JJ*KK**(kk-1)))==0
    n0=kk-1
    # Coordinates of (1-zeta)*zeta^j in the basis 1,zeta and second invariant n.
    assert abs(s.Matrix([[1,-1,n0],[1,2,n0],[-2,-1,n0]]).det())==9*n0
print("Higher monomial normal forms, residual degree and K0 witnesses OK")

# Relative geometry: phases, affine modification, reflected mixed bands.
p_phases=[th[0]-th[1]+th[2] for _,th,_ in phase_data]
assert p_phases==[-6,0,8,-24,-14] and all((v+8)%32 for v in p_phases)
assert s.expand(T*(s0+r)-h-(r**2+B*r**3+p_rel+s0+s0*(T-1)))==0
zeta,eps=s.symbols("zeta eps", real=True)
half=(zeta**2+eps**2)/(1+zeta**2*eps**2)
assert s.cancel(half*half.subs(zeta,1/zeta)-1)==0
assert half.subs(zeta,s.I*eps)==0 and half.subs(eps,0)==zeta**2
assert s.cancel(half.subs(eps,1)-1)==0
for sign in (-1,1):
    assert s.cancel(half.subs(zeta,sign)-1)==0
print("Joint potential: phase gap, conic equation and half-disc end identities OK")

# Moving localization in sections 24-25. Test a polynomial basis via a
# combinatorial recursion independent of symbolic Groebner reduction.
from functools import lru_cache
from math import comb
def add_degree(m,n):
    return tuple(m[i]+n[i] for i in range(3))
def shift_degree(m,N):
    return tuple(m[i]-N*nu1[i] for i in range(3))
def ki_rel(i):
    pi,qi=phase_data[i][0]
    return (0,0,pi,0,0,qi-1)
@lru_cache(None)
def ht_rel(i,j,m):
    return max(sum(v*h for v,h in zip(vertex,m))+kj-ki
               for vertex,ki,kj in zip(a_rel,ki_rel(i),ki_rel(j)))
@lru_cache(None)
def replace_w(i,j,m,d):
    # w^d t_m in the basis z^l t_{m-N nu1} with w=1+z-Q1 z^{-2} K.
    assert d>=0
    if d==0:
        return {(m,0,0):1}
    sums=Counter()
    for a0 in range(d+1):
        shifted=shift_degree(m,a0)
        remainder=3*a0+ht_rel(i,j,m)-ht_rel(i,j,shifted)
        assert remainder>=0
        assert ht_rel(i,j,shifted)+remainder-shifted[0]==ht_rel(i,j,m)-m[0]
        # (1+z)^(d-a0) * (-Q1 z^{-2})^a0 * w^remainder t_shifted
        if a0==0:
            terms={(m,0,0):1}
        else:
            terms=replace_w(i,j,shifted,remainder)
        for (mp,l,N),fac in terms.items():
            for l0 in range(d-a0+1):
                sums[mp,l+l0-2*a0,N+a0]+=fac*(-1)**a0*comb(d,a0)*comb(d-a0,l0)
    return {key:val for key,val in sums.items() if val}
def multiply_rel(i,j,k,m,n):
    h12=ht_rel(i,j,m)+ht_rel(j,k,n)
    tot=add_degree(m,n)
    terms=replace_w(i,k,tot,h12-ht_rel(i,k,tot))
    for mp,l,N in terms:
        assert mp==shift_degree(tot,N)
        assert -2*N<=l<=h12-ht_rel(i,k,mp)
        for ray_index in [1,2]:
            assert N<=h12-sum(v*u for v,u in zip(a_rel[ray_index],tot))-ki_rel(k)[ray_index]+ki_rel(i)[ray_index]
    return terms
mixed_seen=False
for i,j,k0,k1 in product(range(5),repeat=4):
    m,n,o=(-1,0,0),(1,0,0),(0,1,-1)
    left,right=Counter(),Counter()
    for (mp,l,N),fac in multiply_rel(i,j,k0,m,n).items():
        mixed_seen |= N>0
        for (b0,l0,N0),fac0 in multiply_rel(i,k0,k1,mp,o).items():
            left[b0,l+l0,N+N0]+=fac*fac0
    for (mp,l,N),fac in multiply_rel(j,k0,k1,n,o).items():
        for (b0,l0,N0),fac0 in multiply_rel(i,j,k1,m,mp).items():
            right[b0,l+l0,N+N0]+=fac*fac0
    assert dict((a,b) for a,b in left.items() if b)==dict((a,b) for a,b in right.items() if b)
assert mixed_seen
assert ww+Q1*KK==s.expand(aa*ee*ff*(gpw+Q1*JJ))
X2,X3,SS,K0=s.symbols('X2 X3 SS K0')
Knew=K0*SS**(-2)
wnew=1+SS-Q1*Knew
assert s.expand(Q2*X2*wnew+Q3*X3*(wnew+Q1*Knew)
                -(Q2*X2+Q3*X3)*(1+SS)+Q1*Q2*X2*Knew)==0
print("Moving open: 625 associativity tests, support windows and point potential OK")

# The moving point is a global complete intersection. Verify the monomial
# supports, the global division identities and the Koszul coefficient ranks.
la1,la2,la3=aa*cc*dd*ee,aa**3*cc*dd**2*ee**4,KK
assert la1*gw==ww and la2*gw==la3*gpw
assert s.expand(la1*la3*(gpw+Q1*JJ)-la2*(ww+Q1*la3))==0
assert set((la1*la3).free_symbols)==set(coords_rel)-{bb}
for mi in (la1,la2,la3):
    assert cox_weight(mi)[:2]==(0,0)
assert s.Matrix([[-1,0,0],[-1,1,1],[0,0,1]]).det()==-1
b1,b2,b3,b4=s.symbols("b1 b2 b3 b4",nonzero=True)
la4=ww-1+Q1*KK
fa,fb,fc,fd=la1-b1,la2-b2,la3-b3,la4-b4
gg0=(1+b4-Q1*b3)/b1
gg1=b2*(1+b4)/(b1*b3)
assert s.expand(b1*(gw-gg0)-(fd-Q1*fc-gw*fa))==0
assert s.expand(b1*b3*(gpw+Q1*JJ-gg1)-
                (la2*fd+(1+b4)*fb-(la1*fc+b3*fa)*(gpw+Q1*JJ)))==0
potential=Q2*X2*(1+SS-Q1*K0)+Q3*X3*(1+SS)
gradient=[v*s.diff(potential,v) for v in (X2,X3,K0,SS)]
assert s.expand(gradient[0]-gradient[2]-Q2*X2*(1+SS))==0
assert gradient[1]==Q3*X3*(1+SS) and gradient[2]==-Q1*Q2*X2*K0
assert gradient[3]==SS*(Q2*X2+Q3*X3)
assert all(s.expand(v.subs({SS:-1,Q1:0,Q3:-Q2*X2/X3}))==0 for v in gradient)
print("Global Koszul graph, moving potential and torus differential coefficients OK")

# Section 27. Elimination and the local charts, with the base coordinates independent.
r27, t27, s27, A27, B27, b27, c27, d27, f27, eta27 = s.symbols("r t s A B b c d f eta")
h27 = A27 + r27 - r27**2 - B27*r27**3
p27 = r27*(t27-1)-A27
uv27 = t27*(s27+r27)-h27
C27 = s27*(A27+r27)+r27**3*(1+B27*r27)
assert s.expand(p27*(s27+r27) - r27*uv27 + C27) == 0
assert s.expand(uv27 - (p27+t27*s27+r27**2+B27*r27**3)) == 0
K27 = d27*f27
Z27 = K27*(b27*c27+eta27)-1
assert s.expand(b27*c27*K27 - 1 - Z27 + eta27*K27) == 0
assert s.cancel(K27.subs(f27,1/(d27*(b27*c27+eta27))).subs(
    {b27:r27, c27:t27-1, eta27:-A27}) - 1/p27) == 0
print("Polar complement and two local charts OK")

def check_filling_windows():
    """The two weight intervals, the folded differentials and the two extensions."""
    a, b, c, d, e, f, t = s.symbols("a b c d e f t")
    variables = a, b, c, d, e, f
    # Rows are the two Cox degrees and twice the height.
    weights = s.Matrix([[-2, -1, 0, 1, 1, 1],
                        [1, 1, 1, -2, 0, -1],
                        [0, 4, -4, 2, 0, -2]])

    def deg(monomial):
        powers = monomial.as_powers_dict()
        return weights * s.Matrix([powers[v] for v in variables])

    def frame(j, k):
        u, v = [(0, 0), (1, 0), (0, 1)][j % 3]
        return s.Matrix([1+u, v, 2*(j//3)-k])

    X, Y = [e, a*e, a*d*e], [c, a*d*c, d*c]
    for i in range(3):
        bottom = frame(i, 0)
        left, right = frame(i+1, 1), frame(i-4, 1)
        top = frame(i-3, 2)
        frames = [bottom, left, right, top]
        for g in frames:
            assert 1 <= g[0] <= 2 and 1 <= g[0]+2*g[1] <= 3
        D = s.zeros(4)
        D[0, 1], D[0, 2] = X[i], Y[i]
        D[1, 3], D[2, 3] = -Y[(i+1) % 3], X[i-1]
        D[1, 0] = t*X[(i+1) % 3]*X[i-1]
        D[3, 2] = t*X[i]*X[(i+1) % 3]
        assert (D*D).expand() == t*a**2*d*e**3*s.eye(4)
        for dst in range(4):
            for src in range(4):
                if D[dst, src]:
                    assert deg(D[dst, src])+frames[dst]-frames[src] == s.Matrix([0, 0, 1])
        assert D.subs({a: 1, d: 1}) == s.Matrix([
            [0, e, c, 0], [t*e**2, 0, 0, -c], [0, 0, 0, e], [0, 0, t*e**2, 0]])

    shift = s.Matrix([0, 0, -1])
    Na = deg(c**2*e**2)
    Nd = Na + deg(f) + shift - 12*shift
    G = frame(1, 1) + deg(c) - deg(c*e)
    assert G == frame(-4, 1) + deg(e) - deg(c*e)
    assert G == s.Matrix([1, 0, -1])
    ca = lambda z: (z[0], z[2]+4*z[1])
    cd = lambda z: (z[1], z[2])
    assert ca(frame(1, 0)) == ca(Na)
    assert cd(frame(2, 0)) == cd(Nd+shift)
    assert ca(G) == ca(Na-deg(e)+shift)
    assert cd(G+deg(a)) == cd(Nd+2*shift)
    assert cd(G) == cd(Nd-deg(c)+6*shift)
    assert ca(G+deg(d)) == ca(Na+7*shift)
    residual = lambda z: z[2]-4*z[1]
    # The d,f Koszul presentation before removing the hyperbolic factor.
    even = Na-12*shift
    exts = [deg(d)+shift, deg(f)+shift]
    fibre = sorted(residual(even+u*exts[0]+v*exts[1]) for u in (0, 1) for v in (0, 1))
    assert fibre == [-4, -3, 5, 6]
    offsets = [residual(z) for z in (2*shift, -deg(c)+6*shift, -deg(c)+2*shift)]
    assert [w-offsets[0] for w in offsets] == [0, 4, 8]
    assert len({tuple(t+w for t in fibre) for w in offsets}) == 3
    P0, P1, Q0, Q1 = s.eye(4).columnspace()
    U, V, Z = Q0-P1, Q1-P0, Q1-P1
    assert Z-U == Q1-Q0 and V-Z == P1-P0
    assert s.Matrix.hstack(Z-U, V-Z).rank() == 2
    print("All three window lifts, six differential entries per lift, shifts, fixed points and K-classes OK")


check_filling_windows()
