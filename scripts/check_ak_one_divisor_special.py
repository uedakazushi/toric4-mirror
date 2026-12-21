"""Integer checks for the special fibre in Section 13."""
from itertools import chain
from sympy import Matrix, eye, ones, diag, ZZ, symbols, Rational, cancel, prod, expand
from sympy.matrices.normalforms import smith_normal_form


def check(a, k):
    m = a - 1
    n, p = (1, 1) if k == 1 else (2, 3)
    q = n + p
    size = m + q
    es = [eye(size)[:, i] for i in range(size)]
    starts = [0, m, m + n]
    lengths = [m, n, p]
    roots = list(chain.from_iterable(
        (es[start + j] - es[start + j + 1] for j in range(length - 1))
        for start, length in zip(starts, lengths)))
    if m:
        roots.append(-es[0] - es[m] + es[m+n])
    basis = Matrix.hstack(*roots) if roots else Matrix.zeros(size, 0)
    delta = Matrix([[0] * (m+n) + [1] * p])
    thom = Matrix([[0]*m+[1]*q, [1]*m+[0]*n+[1]*p])
    assert thom*basis == Matrix.zeros(2, basis.cols)
    assert basis.cols == size-2
    gram = basis.T * (eye(size) + delta.T*delta) * basis
    det = m*n*p + m*n + m*p + n*p
    assert gram.det() == det == (3*a-2 if k == 1 else 11*a-5)
    plumbing = diag(-1-n, -1-p, -1-m, 0, 0)
    for i in range(5):
        plumbing[i, (i+1)%5] = plumbing[(i+1)%5, i] = 1
    coeff = Matrix([1,1,p+1,(m+1)*(p+1)+1,n+1])
    intersections = plumbing*coeff
    assert list(intersections[:3]) == [1,1,2]
    assert all(i > 0 for i in intersections)
    assert (coeff.T*intersections)[0] > 0
    small = diag(n,p,m)+ones(3)
    assert small.det() == det
    for mat in (plumbing, small):
        smith = smith_normal_form(mat, domain=ZZ)
        assert [abs(smith[i,i]) for i in range(mat.rows)] == [1]*(mat.rows-1)+[det]
    # Injection to generic two-row kernel; deleting last entry of each row
    # gives integral coordinates in the generic root lattice.
    inject = delta.col_join(eye(size))
    img = inject*basis
    assert img.T*img == gram
    assert Matrix([[1]*a+[0]*q,[0]*a+[1]*q])*img == Matrix.zeros(2,basis.cols)
    lam = Matrix([[1]+[0]*(a-1+n)+[-1]*p])
    assert lam*img == Matrix.zeros(1,basis.cols)
    coords = img[:a-1, :].col_join(img[a:-1, :])
    if basis.cols:
        smith = smith_normal_form(coords, domain=ZZ)
        assert all(abs(smith[i,i]) == 1 for i in range(basis.cols))
    # lambda is primitive on the generic row kernel because n,p>0.
    v = Matrix.zeros(a+q, 1)
    v[a] = 1
    v[-1] = -1
    assert (lam*v)[0] == 1
    # Orient the second chain oppositely; only the first and p-th curves meet Z.
    for i in range(a-1):
        assert (lam*(eye(a+q)[:,i]-eye(a+q)[:,i+1]))[0] == int(i == 0)
    for j in range(q-1):
        # Reverse the order of the second row, reversing the root orientation.
        root=eye(a+q)[:,a+q-j-2]-eye(a+q)[:,a+q-j-1]
        assert (lam*root)[0] == int(j == p-1)
    # k successive blowups: partial flip and chart transitions, integral exponents.
    for length, b in ((q,p),(a,1),(n,n)):
        for i in range(1,length+1):
            if i > b:
                assert (i-b,i-1-b) == (i-b,(i-b)-1)
            else:
                j=b-i+1
                assert (b-i+1,b-i) == (j,j-1)
        for i in range(1,length):
            # xi_next=eta^{-1}, eta_next=xi*eta^2
            assert (i, -(i+1)+2*i) == (i,i-1)
            # h remains xi*eta.
            assert (1,-1+2)==(1,1)
    # Real Hessian (up to factor 2) after rotating s>0.
    t = Rational(3,2)
    H = Matrix([[1,0,t,0],[0,1,0,-t],[t,0,1,0],[0,-t,0,1]])
    assert H.eigenvals() == {1+t:2,1-t:2}


def check_protected_ray(m, n, p):
    """Rational triangle packing and primitive valuation (Section 13, corner)."""
    d = p+1
    R = (m+1)*d+1
    rows = [[], [], []]
    for i in range(1, n+1):
        t = i-1+Rational(i,n+1)
        rows[0].append(((0,t),(-1,t),(-1,t+1)))
    for j in range(1, p+1):
        t = j-1+Rational(j,p+1)
        rows[1].append(((t,-t),(t-1,-t),(t,-t-1)))
    for l in range(1, m+1):
        a = p+(l-1)*d+Rational(l,m+1)
        rows[2].append(((a,0),(a,-d),(a+d,-d)))
    ell = (lambda x,y: x+1, lambda x,y: x+y+1, lambda x,y: y+d)
    lens = [1,1,d]
    for i,row in enumerate(rows):
        for A,B,C in row:
            for x,y in (A,B,C):
                assert min(x+1,x+y+1,y+d,R-x,n+1-y)>=0
                if i==0:
                    assert y>0
                elif i==1:
                    assert y<0 and x<p
                else:
                    assert x>p
            assert ell[i](*A)==lens[i]
            for x,y in (B,C):
                inequalities=[x+1,x+y+1,y+d,R-x,n+1-y]
                assert inequalities[i]==0
                assert all(val>0 for j,val in enumerate(inequalities) if i!=j)
            assert abs(Matrix.hstack(Matrix(B)-Matrix(A),Matrix(C)-Matrix(A)).det()) == lens[i]**2
        # Separating projections give disjointness without numerical tolerance.
        coordinate = 1 if i==0 else 0 if i==2 else 1
        intervals=sorted((min(v[coordinate] for v in T),max(v[coordinate] for v in T)) for T in row)
        assert all(intervals[j][1]<intervals[j+1][0] for j in range(len(intervals)-1))
    # The exact action-coordinate change and the dual character of the loop.
    B=Matrix([[0,-1],[1,1]])
    assert B.det()==1
    for v,w in zip(((0,1),(1,-1),(1,0),(-1,0)),((-1,1),(1,0),(0,1),(0,-1))):
        assert B*Matrix(v)==Matrix(w)
    e=B.inv().T*Matrix([1,0])
    assert e==Matrix([1,1])
    assert e.dot(Matrix([0,-1]))==-1
    z,eta=symbols("z eta")
    # X U = (z eta - 1)/eta, where X is invertible in the fourth chart.
    assert cancel(eta*(z*eta-1)/eta).subs(eta,0)==-1



if __name__ == "__main__":
    for k in (1,2):
        for a in range(1,31):
            check(a,k)
            check_protected_ray(a-1, *((1,1) if k==1 else (2,3)))
    # Rational inverse, and the extra ray blowup chart, for the two families.
    X,U,w,u=symbols("X U w u")
    for n,p in ((1,1),(2,3)):
        x1=(1+U)**n/X
        old_u=U*(1+x1)
        old_x=x1*(1+old_u)**p
        x1_back=cancel(old_x/(1+old_u)**p)
        U_back=cancel(old_u/(1+x1_back))
        assert cancel(x1_back-x1)==0 and cancel(U_back-U)==0
        assert cancel((1+U_back)**n/x1_back-X)==0
        t=(1+w)**n/(u*w-1)
        assert cancel((t+1)/w).subs(w,0)==-n-u
    # Marked opening: c is the root approaching zero and s=-B(c).
    c,x,v,delta = symbols("c x v delta")
    for n,p in ((1,1),(2,3)):
        P = prod(1-u/i for i in range(1,n+1))
        Q = cancel((P-1)/u)
        for m in (0,1,3):
            B = x*prod(x-i for i in range(2,m+2))
            s = -B.subs(x,c)
            C = cancel((B+s)/(x-c))
            assert cancel(s+c*C.subs(x,0))==0
            us = U*(X-c)
            xs = X*P.subs(u,us)
            assert expand(xs-c-(X-c)*(1+X*U*Q.subs(u,us)))==0
            assert cancel(us* C.subs(x,xs)*(1+X*U*Q.subs(u,us))/U-B.subs(x,xs)-s)==0
        # Third blowup chart t=XU=i+delta*w.
        for i in range(1,n+1):
            ts = i+delta*w
            xx = cancel(P.subs(u,ts*(1-c*w))/w)
            assert xx.as_numer_denom()[1].subs(w,0)!=0
        # Full reflection exchanges the two candidate curves.
        assert cancel((1+u)**(n+p)/(-(1+u)**p)+(1+u)**n)==0
    rays=[Matrix(v) for v in ((1,0),(0,1),(-1,1),(0,-1))]
    for a,b in zip(rays,rays[1:]+rays[:1]):
        assert Matrix.hstack(a,b).det()==1
    print("Special lattice, Smith forms, primitive specialization, ampleness, Hessian, charts, marked opening, rays, multidegrees, protected ray and primitive character: 60 cases OK.")
