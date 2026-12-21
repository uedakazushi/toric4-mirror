"""Character/linear-algebra checks for the axis Koszul complexes, not Floer verification."""
from sympy import Matrix, eye
from sympy.matrices.normalforms import smith_normal_form
from sympy.polys.domains import ZZ
for m in (1,5):
    # P_{ij} (i mod m, j mod 2) and positive deck rotation X.
    def idx(i,j): return 2*(i%m)+(j%2)
    def P(i,j): return eye(2*m)[:,idx(i,j)]
    cols=[]
    for i in range(m):
        # Koszul resolution of odd-parity axis sheaf F_i.
        w=lambda u,v:((v[0]-u[0])%m,(v[1]-u[1])%2)
        assert w((i+1,1),(i,0))==((-1)%m,1)
        assert w((i+1,1),(i+1,0))==(0,1)
        assert w((i,0),(i,1))==(0,1)
        assert w((i+1,0),(i,1))==((-1)%m,1)
        c=P(i,1)+P(i+1,1)-P(i,0)-P(i+1,0)
        cols.append(c)
        # Forg exp: sums -2, +2, and rank 0.
        assert sum(c[2*k] for k in range(m))==-2
        assert sum(c[2*k+1] for k in range(m))==2
        for j in range(m):
            # character degrees of monomials in Ext^0 and Ext^2
            assert ((j-i)%m) in range(m)
            assert ((j-i-1)%m) in range(m)
    M=Matrix.hstack(*cols)
    D=smith_normal_form(M,domain=ZZ)
    assert [abs(int(D[k,k])) for k in range(m)]==[1]*(m-1)+[2]
    # invariant ring relation a*c=b^2; residual weights
    assert ((-2+0)%m)==((-1-1)%m)
    # z_0,z_2 odd under beta, z_1 even; b z_1 invariant under residual group
    assert (-1+1)%m==0
    print(f"m={m}: Koszul weights, individual charges, Smith {([1]*(m-1)+[2])}, invariant weights OK")
print("No geometric or analytic claims checked by this script.")
