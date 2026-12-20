"""Enumerate reflexive polygons and the index of their primitive normal lattice.

Python 3.9+, standard library only. Use --tex for table rows.
Input theorem: Poonen--Rodriguez-Villegas, Lattice polygons and the number 12,
Theorem 1. No list of polygon representatives is used as input.
"""
from collections import Counter
from itertools import combinations
from math import gcd
import argparse


def det(p, q):
    return p[0]*q[1]-p[1]*q[0]


def edges(v):
    return zip(v, v[1:]+v[:1])


def dihedral(v):
    for w in (v, v[::-1]):
        for i in range(len(v)):
            yield w[i:]+w[:i]


def defects(n, total):
    """All n-tuples of 2-a_i in [0,4] summing to 12-B."""
    if n == 0:
        if total == 0:
            yield ()
        return
    for d in range(max(0, total-4*(n-1)), min(4, total)+1):
        for tail in defects(n-1, total-d):
            yield (d,)+tail


def boundary(d):
    """Return a single closed CCW convex boundary or None."""
    v = [(1, 0), (0, 1)]
    for i in range(1, len(d)+1):
        a = 2-d[i % len(d)]
        v.append((a*v[-1][0]-v[-2][0], a*v[-1][1]-v[-2][1]))
    if v[-2:] != v[:2]:
        return None
    v = tuple(v[:-2])
    if len(set(v)) != len(v):
        return None
    for p, q in edges(v):
        assert det(p, q) == 1
        if any(det(p, r)+det(r, q) > 1 for r in v):
            return None
    return v


def vertices(q):
    """Omit intermediate lattice points of straight edges."""
    return tuple(p for i, p in enumerate(q)
                 if det(q[i-1], q[(i+1) % len(q)]) != 2)


def score(q):
    # Select one easily printed coordinate representative.
    return (max(abs(a) for p in q for a in p),
            sum(abs(a) for p in q for a in p), q)


def normals(q):
    ns = []
    for p, r in edges(q):
        x, y = r[1]-p[1], p[0]-r[0]
        g = gcd(x, y)
        assert g == det(p, r) and g > 0
        ns.append((x//g, y//g))
    return tuple(ns)


def index(ns):
    g = 0
    for p, q in combinations(ns, 2):
        g = gcd(g, det(p, q))
    return g


def primitive_lengths(q):
    return tuple(gcd(p[0]-r[0], p[1]-r[1]) for p, r in edges(q))


def all_but_one(q):
    """Is some open half-plane through 0 incident to ≥B-1 normal vectors?"""
    ns = normals(q)
    lengths = primitive_lengths(q)
    # Rotate to a first ray. Equal rays are included and opposite rays excluded.
    return any(sum(m for n, m in zip(ns, lengths)
                   if n != first and det(first, n) <= 0) <= 1 for first in ns)


def canonical(q):
    """Canonical dihedral code of the boundary, including intermediate points."""
    v = []
    for (p, r), length in zip(edges(q), primitive_lengths(q)):
        x, y = p
        dx, dy = (r[0]-x)//length, (r[1]-y)//length
        v.extend((x+t*dx, y+t*dy) for t in range(length))
    assert all(det(p, r) == 1 for p, r in edges(v))
    d = tuple(2-det(v[i-1], v[(i+1) % len(v)]) for i in range(len(v)))
    return min(dihedral(d))


def construction_ids(rows):
    lookup = {canonical(q): i for i, (_, _, _, q) in enumerate(rows, 1)}
    assert len(lookup) == len(rows)
    # The polygons all have unique interior point (1,1) before translation.
    ids = []
    for k in (3, 2, 1, 0):
        q = ((-1, 1), (-1, 0), (k-1, -1))
        if k < 3:
            q += ((2, -1),)
        ids.append(lookup[canonical(q)])
    ids.append(lookup[canonical(((-1, 2), (-1, 0), (1, -1)))])
    return ids


def polygons():
    for b in range(3, 10):
        for d in defects(b, 12-b):
            if d != min(dihedral(d)) or not boundary(d):
                continue
            q = min((vertices(boundary(w)) for w in dihedral(d)), key=score)
            ns = normals(q)
            assert sum(primitive_lengths(q)) == b
            assert sum(primitive_lengths(ns)) == 12-b
            yield b, len(q), index(ns), q


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--tex', action='store_true', help='emit LaTeX body rows')
    args = cli.parse_args()
    rows = sorted(polygons())
    assert len(rows) == 16
    half = [i for i, (_, _, _, q) in enumerate(rows, 1) if all_but_one(q)]
    ids = construction_ids(rows)
    assert ids == [1, 3, 5, 7, 2]
    assert half == sorted(ids)
    if not args.tex:
        print('ID  B  vertices  normal-index  coordinates')
    for i, (b, n, h, q) in enumerate(rows, 1):
        points = ','.join('(%d,%d)' % p for p in q)
        if args.tex:
            print(r'%d & %d & %d & %d & $%s$ \\' % (i, b, n, h, points))
        else:
            print('%2d %2d %5d %12d       %s' % (i, b, n, h, points))
    if not args.tex:
        print('All but one in an open half-plane:', half)
        print('Construction IDs (k=3,2,1,0; second triangle):', ids)
        print('By normal index:', sorted(Counter(t[2] for t in rows).items()))


if __name__ == '__main__':
    main()
