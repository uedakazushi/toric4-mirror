"""Integral arithmetic in the A2 boundary-cocore section, not a Floer proof."""
from itertools import combinations
from sympy import Matrix, ZZ, eye
from sympy.matrices.normalforms import smith_normal_form

def smith(a):
    d = smith_normal_form(a, domain=ZZ)
    return [abs(int(d[i, i])) for i in range(min(d.shape)) if d[i, i]]

for m in (1, 5):
    # meridians of C_t -> (C*)^2; remaining puncture is their negative sum
    assert smith(Matrix([[1, 0], [0, 1]])) == [1, 1]
    assert smith(Matrix([[2, 0], [0, 1]])) == [1, 2]
    b1_generic = 2*((m-1)//2)+(m+3)-1
    b1_special = m+2-1
    assert (b1_generic-1, b1_special-1) == (2*m, m)
    print(f"m={m}: H3 free ranks {2*m}, {m}; special H2 torsion Z/2")

m = 5
X = Matrix(m, m, lambda i,j: int(i == (j+1)%m))
N = eye(m)+X
A = Matrix.vstack(-N,N)
assert abs(N.det()) == 2 and smith(A) == [1,1,1,1,2]
for k in range(1,m):
    for ids in combinations(range(m),k):
        assert smith(A[:, list(ids)]) == [1]*k
assert all(int(x)%2 == 0 for x in A*Matrix([1]*m))
# Weight convention: (exponents z0,z1,z2) -> (b-a,c-a).
def weight(mon):
    a,b,c=mon
    return ((b-a)%5,(c-a)%2)
assert weight((0,0,1)) == (0,1)
assert weight((1,0,0)) == (4,1)
assert weight((1,2,0)) == (1,1)
assert weight((0,0,2)) == weight((2,2,0)) == (0,0)
print("candidate orbit: Smith [1,1,1,1,2]; all 30 nonempty proper subsets primitive")
print("2x2 candidate map: character weights and invariant determinant verified")
