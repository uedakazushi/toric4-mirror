"""Integer checks for the special fibre in Section 13."""
from itertools import chain
from sympy import Matrix, eye, ones, diag, ZZ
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


if __name__ == "__main__":
    for k in (1,2):
        for a in range(1,31):
            check(a,k)
    print("Special-fibre lattice, plumbing Smith forms, primitive specialization: 60 cases OK.")
