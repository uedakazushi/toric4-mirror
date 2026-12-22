"""Finite checks for the interval/arc recognition in higher dimensional pants.
The proof of the dg quotient and geometric comparison is in papers/ak-a2-hms.tex.
"""
from itertools import combinations, permutations

for m in range(2, 8):
    arcs = tuple(range(m + 1))
    intervals = {(i, j): frozenset(range(i + 1, j + 1))
                 for i, j in combinations(arcs, 2)}
    for l in range(1, m + 1):
        punctures = tuple(p for p in range(1, m + 1) if p != l)
        counts = {0: 0, 1: 0}
        for (i, j), interval in intervals.items():
            chosen = tuple(a for a in arcs if a not in (i, j))
            n = sum(all(a in (p-1, p) for a, p in zip(chosen, ps))
                    for ps in permutations(punctures))
            assert n == int(l in interval), (m, l, i, j, n)
            counts[n] += 1
        assert counts[1] == l * (m-l+1)
        # All surviving vertices connected by removing an endpoint other
        # than l; each endpoint variable appears on an edge, hence becomes
        # invertible on the connected component via the two stop triangles.
        surviving = {I for I in intervals.values() if l in I}
        start = frozenset([l])
        visited, labels = {start}, set()
        while True:
            old = visited.copy()
            for I in tuple(visited):
                for J in surviving:
                    if len(I ^ J) == 1:
                        labels.update(I ^ J)
                        visited.add(J)
            if visited == old:
                break
        assert visited == surviving
        assert labels == set(punctures)
    print(f"m={m}: unique assignments and surviving interval graph OK")

# In the three variable example, the two-step maps on interval modules
# are quotient and multiplication. At monomial level, check composition
# on both cyclic modules R/(z_I), which are monomial quotient rings.
m = 3
for j, J in [(2, {3}), (1, {2, 3})]:
    K = J | {j}
    def survives(e, I):
        return not all(e[i-1] > 0 for i in I)
    def mult(e):
        return tuple(v + int(i == j) for i, v in enumerate(e, 1))
    from itertools import product
    for e in product(range(4), repeat=m):
        # R/(z_K) -> R/(z_J) -> R/(z_K)
        if survives(e, K):
            direct = mult(e) if survives(mult(e), K) else None
            composite = mult(e) if survives(e, J) else None
            if composite is not None and not survives(composite, K):
                composite = None
            assert direct == composite
        # R/(z_J) -> R/(z_K) -> R/(z_J)
        if survives(e, J):
            direct = mult(e) if survives(mult(e), J) else None
            composite = mult(e) if survives(mult(e), K) and survives(mult(e), J) else None
            assert direct == composite
print("m=3: quotient/multiplication compositions OK")
