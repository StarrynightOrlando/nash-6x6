"""Optional checks for Section 6. Python 3.10+, standard library only.

Check the clique cover and the local implication for every allowable
set of starts. No search for games or for maximum independent sets.
"""
from collections import Counter
from itertools import combinations

OMEGA = frozenset(range(12))
DIGITS = "012345 012356 013456 012367 013467 014567 012378 013478 014578 014589"
TYPES = dict(zip("ABCDEFGHIJ", (tuple(map(int, s)) for s in DIGITS.split())))


def translated(letter, i):
    return frozenset((j+i) % 12 for j in TYPES[letter])


def adjacent(a, b):
    return len(a & b) == 5


def clique(*fs):
    assert all(adjacent(a, b) for a, b in combinations(fs, 2))
    return frozenset(fs)


def cyclic(f):
    # Constant signs of the polynomial with roots at the chosen labels.
    return len({sum(x > j for x in f) % 2 for j in OMEGA - f}) == 1


def starts():
    for k in range(7):
        for T in combinations(range(12), k):
            if all((i+1) % 12 not in T for i in T):
                yield T


def verify():
    old = set(filter(cyclic, map(frozenset, combinations(OMEGA, 6))))
    assert len(old) == 112
    f = translated
    assert old == {f(a, i) for a in TYPES for i in OMEGA}
    assert [len({f(a, i) for i in OMEGA}) for a in TYPES] == [12]*9 + [4]
    swap = {a for a in old if frozenset(j ^ 1 for j in OMEGA-a) in old}
    assert len(swap) == 76

    K, L, R, blocks, extra = {}, {}, {}, [], {}
    for i in OMEGA:
        K[i] = clique(f("A", i), f("A", i+1), f("B", i), f("C", i))
        L[i] = clique(f("B", i+1), f("D", i), f("E", i))
        R[i] = clique(f("C", i), f("E", i), f("F", i))
        P = clique(f("D", i+1), f("G", i), f("H", i))
        Q = clique(f("F", i+7), f("G", i), f("I", i+7))
        blocks.extend([K[i], L[i], R[i], P, Q])
        U = frozenset((i+j) % 12 for j in range(7))
        assert K[i] == {x for x in old if x <= U}
        extra[i] = {j: U-{(i+j) % 12} for j in (1, 3, 5)}
        assert clique(*extra[i].values()).isdisjoint(old)
    assert len(set(blocks)) == 60
    assert len({g for row in extra.values() for g in row.values()}) == 36

    counts = Counter()
    for T in starts():
        counts[len(T)] += 1
        marks = {(i-1) % 12 for i in T}
        available = [sorted(set(range(r, 12, 4)) - marks) for r in range(4)]
        if all(available):
            chosen = {row[0] for row in available}
        else:
            q = available.index([])
            chosen = {j for r in ((q-1) % 4, (q+1) % 4) for j in available[r][:2]}
        assert len(chosen) == 4 and chosen.isdisjoint(marks)
        cover = list(blocks)
        for j in OMEGA:
            if j in chosen:
                cover.append(clique(f("H", j), f("J", j-1)))
                cover.append(clique(f("I", j), f("J", j)))
            else:
                cover.append(clique(f("H", j), f("I", j)))
        assert len(cover) == len(set(cover)) == 76
        assert Counter(a for h in cover for a in h) == Counter({a: 2 for a in old})
        removed = set().union(*(K[i] for i in T))
        assert len(removed) == 4*len(T)
        reserved = {K[i] for i in T}
        for i in T:
            j = (i-1) % 12
            edge = clique(f("H", j), f("I", j))
            possible = {L[i], R[j], L[j], R[i], edge}
            assert possible <= set(cover) and not possible & reserved
            reserved |= possible
            assert all(adjacent(extra[i][5], g) for g in L[i])
            assert all(adjacent(extra[i][1], g) for g in R[j])
            # If all three blocks had an old representative, two of the
            # representatives (or one and the new vertex) would be adjacent.
            for a in L[j]-removed:
                for b in R[i]-removed:
                    for c in edge-removed:
                        U = (a, b, c, extra[i][3])
                        assert any(adjacent(x, y) for x, y in combinations(U, 2))
    assert [counts[i] for i in range(7)] == [1, 12, 54, 112, 105, 36, 2]
    print("Original facets:", len(old))
    print("Complementary pairs under the swap:", len(swap))
    print("Admissible start sets:", sum(counts.values()))
    print("All incidence and distinctness checks passed.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled.")
    verify()
