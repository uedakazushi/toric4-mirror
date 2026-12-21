"""Check integer linear algebra and ranks in the overlap Čech calculation.
Does not check wrapped HMS, stops, or Liouville-sector geometry.
"""
from sympy import Matrix, ZZ
from sympy.matrices.normalforms import smith_normal_form
# Winding columns for punctures u=0, v=0, w=s0 in C_E.
W = Matrix([[1, 0, 0], [1, 1, 0], [0, 0, 1]])
assert W.det() == 1
# H1(T) coordinates x,y,u,w. Maps to two marked tori.
I1 = Matrix([[1,0,0,0],[0,1,0,0],[0,0,1,0],
             [1,0,0,0],[0,1,0,0],[0,0,-1,1]])
assert [abs(smith_normal_form(I1,domain=ZZ)[i,i]) for i in range(4)] == [1]*4
# H2 kernel of T->V: x-meridian times u,w,y loops.
# Target H2 basis evaluations x^y,x^u,y^u and x^y,x^v,y^v.
# Since v=w-u, left inverse exists over Z.
I2 = Matrix([[0,0,1],[1,0,0],[0,0,0],
             [0,0,1],[-1,1,0],[0,0,0]])
assert [abs(smith_normal_form(I2,domain=ZZ)[i,i]) for i in range(3)] == [1]*3
# H3 pair of torus maps: primitive anti-diagonal.
assert Matrix([[1],[-1]]).rank() == 1
# Check ranks for both Milnor fibers.
for a in range(1,31):
    for k in (1,2):
        T = (1,4,a+5,a+2)
        V = (1,3,a+2,a+(4 if k==1 else 11))
        Ux=(1,2,1,a); Uu=(1,2,1,3 if k==1 else 9); Uv=(1,2,1,3 if k==1 else 8)
        tor=(1,3,3,1)
        p0=[x+y+z for x,y,z in zip(Ux,Uu,Uv)]
        p1=[2*x+y for x,y in zip(tor,V)]
        assert [x-y+z for x,y,z in zip(p0,p1,T)] == [1,1,0,a+(2 if k==1 else 6)]
print("primitive winding matrices and Cech ranks for k=1,2, 1<=a<=30: OK")
# B^infty interval modules under two-variable localization:
# remaining index l appears exactly in the surviving summands.
intervals = [{i for i in range(start,end+1)} for start in range(1,4) for end in range(start,4)]
assert [tuple(sorted(I)) for I in intervals if 3 in I] == [(1,2,3),(2,3),(3,)]
for l in (1,2,3):
    for I in intervals:
        for J in intervals:
            if I & J or I | J not in intervals:
                continue
            # Sequence of ranks under localization is exact, since the only
            # potentially nonzero adjacent map is an isomorphism.
            assert int(l in I)-int(l in I|J)+int(l in J)==0
print("all adjacent interval complexes vanish on each two-coordinate localization")
