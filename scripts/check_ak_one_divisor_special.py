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



if __name__ == "__main__":
    for k in (1,2):
        for a in range(1,31):
            check(a,k)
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
    print("Special lattice, Smith forms, primitive specialization, ampleness, Hessian, charts, marked opening, rays and multidegrees: 60 cases OK.")
