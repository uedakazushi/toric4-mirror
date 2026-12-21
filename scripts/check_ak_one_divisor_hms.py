"""Checks the smooth fan and the input to the finite presentation of SH^0.
This is a combinatorial check, not a computation of the Floer structure constants.
"""
from itertools import combinations, product

EX, EY, EU = (1, 0, 0), (0, 1, 0), (0, 0, 1)

def neg(v):
    return tuple(-x for x in v)

def add(u, v):
    return tuple(x + y for x, y in zip(u, v))

def det(a, b, c):
    return (a[0]*(b[1]*c[2]-b[2]*c[1])
            - a[1]*(b[0]*c[2]-b[2]*c[0])
            + a[2]*(b[0]*c[1]-b[1]*c[0]))

def subdivide(facets, u, v):
    w = add(u, v)
    edge = {u, v}
    out = set()
    assert len([f for f in facets if edge <= f]) == 2
    for f in facets:
        if edge <= f:
            out.add(frozenset((f - {u}) | {w}))
            out.add(frozenset((f - {v}) | {w}))
        else:
            out.add(f)
    return out, w

def check(a, k):
    facets = {frozenset(f) for f in product(
        (EX, neg(EX)), (EY, neg(EY)), (EU, neg(EU)))}
    u = neg(EX)
    v = neg(EY)
    for j in range(1, a + 1):
        facets, u = subdivide(facets, u, v)
        assert u == (-1, -j, 0)
    facets, w = subdivide(facets, v, neg(EU))
    assert w == (0, -1, -1)
    if k == 2:
        facets, w2 = subdivide(facets, v, w)
        facets, w3 = subdivide(facets, w2, w)
        facets, w5 = subdivide(facets, w2, w3)
        assert (w2, w3, w5) == ((0, -2, -1), (0, -3, -2), (0, -5, -3))
    rays = set().union(*facets)
    edges = {frozenset(e) for f in facets for e in combinations(f, 2)}
    n = a + (7 if k == 1 else 10)
    assert len(rays) == n and len(edges) == 3*n-6 and len(facets) == 2*n-4
    assert all(abs(det(*f)) == 1 for f in facets)
    assert all(not (min(r[1] for r in f) < 0 < max(r[1] for r in f)) for f in facets)
    cliques3 = {frozenset(c) for c in combinations(rays, 3)
                if all(frozenset(e) in edges for e in combinations(c, 2))}
    assert cliques3 == facets
    # Any clique of size >=4 would contain one of these triangles.
    assert not any(all(frozenset((r, s)) in edges for s in f)
                   for f in facets for r in rays - f)
    zero = {r for r in rays if r[1] == 0}
    assert zero == {EX, neg(EX), EU, neg(EU)}
    zero_nonfaces = {frozenset(e) for e in combinations(zero, 2)
                     if frozenset(e) not in edges}
    assert zero_nonfaces == {frozenset((EX, neg(EX))), frozenset((EU, neg(EU)))}
    assert n*(n-1)//2-len(edges) == (n-3)*(n-4)//2

if __name__ == "__main__":
    for a in range(1, 31):
        for k in (1, 2):
            check(a, k)
    print("60 fans: smoothness, flag property, winding-zero square, minimal nonface count OK")
