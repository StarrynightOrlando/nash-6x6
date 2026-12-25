"""Cross-check the 5 x 5 draft, without importing verify.py or its data.

Use tuples of vertices, keep labeled completions, hit odd edge stars, leave
the high columns unordered and try actual symmetric degree assignments.
This program shares the mathematical reduction and was written in the same
research session. It is not external peer review.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations as choose, permutations


def check(test):
    if not test:
        raise ValueError("audit failed")


@lru_cache(None)
def triangles(tet):
    return tuple(choose(tet, 3))


def patches(n, k):
    # The last vertex is the apex. The two poles are k and k+1.
    start = [tuple(sorted((i, (i+1) % k, pole, n-1)))
             for i in range(k) for pole in (k, k+1)]
    extensions = defaultdict(list)
    for tet in choose(range(n-1), 4):
        for t in triangles(tet):
            extensions[t].append(tet)
    used = Counter(t for tet in start for t in triangles(tet))

    def visit(family, boundary):
        if not boundary:
            graph = {e for tet in family for e in choose(tet, 2)}
            if len(graph) == n + len(family) and all(
                    sum(i in f for f in family) == 2 * sum(i in e for e in graph) - 4
                    for i in range(n)):
                yield tuple(family)
            return
        if len(family) == n * (n-3) // 2:
            return
        def candidates(tri):
            return [t for t in extensions[tri] if t not in family and
                    all(used[s] < 2 for s in triangles(t))]
        choices = min(map(candidates, sorted(boundary)), key=len)
        for tet in choices:
            used.update(triangles(tet))
            yield from visit(family + [tet], boundary.symmetric_difference(triangles(tet)))
            used.subtract(triangles(tet))

    yield from visit(start, {t for t in used if used[t] == 1})


def possible_marks(family, n):
    limit = 2 if n == 8 else 4
    stars = defaultdict(set)
    adjacent = defaultdict(set)
    owner = {}
    for i, tet in enumerate(family):
        for e in choose(tet, 2):
            stars[e].add(i)
        for tri in triangles(tet):
            if tri in owner:
                j = owner[tri]
                adjacent[i].add(j)
                adjacent[j].add(i)
            else:
                owner[tri] = i
    odd = [s for s in stars.values() if len(s) % 2]
    bad = {x for e in stars if len(stars[e]) % 2 for x in e}
    if len(bad) > 2 * limit:
        return
    universe = set(range(len(family)))

    def two_colors(delset):
        unseen = universe - delset
        sides = [set(), set()]
        while unseen:
            stack = [(unseen.pop(), 0)]
            while stack:
                v, c = stack.pop()
                if v in sides[1-c]:
                    return False
                if v not in sides[c]:
                    sides[c].add(v)
                    stack.extend((w, 1-c) for w in adjacent[v] - delset)
                    unseen.discard(v)
        return True

    seen = set()

    def hit(marked, todo):
        if marked in seen:
            return
        seen.add(marked)
        left = limit - len(marked)
        if any(sum(v in family[i] for i in marked) + left < 2 for v in bad):
            return
        if todo:
            if left:
                for i in min(todo, key=len):
                    yield from hit(marked | {i}, [g for g in todo if i not in g])
            return
        if two_colors(marked):
            yield tuple(family[i] for i in marked)
        if left:
            for i in universe - marked:
                yield from hit(marked | {i}, [])

    yield from hit(frozenset(), odd)


def collect():
    kept = set()
    hist = set()
    for n, k in [(8, 4), (9, 4), (9, 6)]:
        number = 0
        for family in patches(n, k):
            number += 1
            for marks in possible_marks(family, n):
                if n == 8:
                    check(len(family) == 16)
                    continue
                check(len(marks) >= 3)
                mult = [sum(x in f for f in marks) for x in range(n)]
                if len(marks) == 3:
                    zero = [j for j, a in enumerate(mult) if not a]
                    check(all(any(x in f and y in f for f in family)
                              for x, y in choose(zero, 2)))
                    hist.add(tuple(mult.count(j) for j in range(4)))
                if len(family) + len(marks) >= 24:
                    kept.add(tuple(sorted((tuple(j for j, f in enumerate(marks) if x in f),
                                           sum(x in f for f in family)) for x in range(n))))
        print(f"audit n={n} ring={k} completions={number}", flush=True)
    check(hist == {(3, 0, 6, 0), (3, 1, 4, 1), (4, 0, 3, 2)})
    table = defaultdict(set)
    for row in kept:
        d = 1 + max(j for s, v in row for j in s)
        for order in permutations(range(d)):
            record = tuple(sorted((sum(2**order[j] for j in s), v) for s, v in row))
            table[tuple(x for x, _ in record)].add(record)
    print("audit signatures", len(table), "records", sum(map(len, table.values())), flush=True)
    return table


@lru_cache(None)
def restrict(x, y):
    return sum(2**k for k, j in enumerate(sorted(x)) if j in y)


def key(rows, i):
    return tuple(sorted(restrict(rows[i], y) for j, y in enumerate(rows) if j != i))


def search(table):
    partial = defaultdict(set)
    seeds = set()
    for sig in table:
        d = max(sig).bit_length()
        for n in range(10):
            partial[d, n].update(choose(sig, n))
        masks = [tuple(i for i in range(d) if v & 2**i) for v in sig]
        seeds.add(min(tuple(sorted(sum(2**p[j] for j in s) for s in masks))
                      for p in permutations(range(d))))

    def generate(sig, d):
        choices = []
        for x in sig:
            low = {j for j in range(d) if x & 2**j}
            choices.append([frozenset(low.union(s))
                            for k in range(d - len(low), (4 if d == 4 else 8) - len(low) + 1)
                            for s in choose(range(d, 8), k)])

        def visit(rows):
            if len(rows) == 10:
                cols = {tuple(i for i, r in enumerate(rows) if j in r) for j in range(8)}
                if len(cols) == 8 and all(len(c) == 5 for c in cols):
                    yield rows
                return
            t = len(rows) - 1
            for x in choices[t]:
                if t and sig[t] == sig[t-1] and sorted(x) < sorted(rows[-1]):
                    continue
                trial = rows + (x,)
                if any(not len(trial)-5 <= sum(j in r for r in trial) <= 5
                       for j in range(d, 8)):
                    continue
                if all(key(trial, i) in partial[len(r), t+1]
                       for i, r in enumerate(trial) if len(r) <= 4):
                    yield from visit(trial)
        yield from visit((frozenset(range(d)),))

    @lru_cache(None)
    def vectors(tags):
        # Consume the multiplicities of (projected mask, degree) pairs.
        def assign(k, remaining):
            if k == 10:
                yield ()
            elif tags[k] == -1:
                for tail in assign(k+1, remaining):
                    yield (0,) + tail
            else:
                for pair in remaining:
                    if pair[0] == tags[k] and remaining[pair]:
                        remaining[pair] -= 1
                        for tail in assign(k+1, remaining):
                            yield (pair[1],) + tail
                        remaining[pair] += 1
        sig = tuple(sorted(x for x in tags if x >= 0))
        return {vec for record in table[sig] for vec in assign(0, Counter(record))}

    def feasible(rows):
        domains = {i: vectors(tuple(-1 if j == i else restrict(x, y)
                                    for j, y in enumerate(rows)))
                   for i, x in enumerate(rows) if len(x) <= 4}
        check(all(domains.values()))

        def solve(left):
            if not left:
                return True
            i = min(left, key=lambda j: len(left[j]))
            for a in left[i]:
                rest = {j: [b for b in domain if b[i] == a[j]]
                        for j, domain in left.items() if j != i}
                if all(rest.values()) and solve(rest):
                    return True
            return False
        return solve(domains)

    for d in (3, 4):
        count = 0
        for sig in sorted(seeds):
            if max(sig).bit_length() == d:
                for rows in generate(sig, d):
                    count += 1
                    check(not feasible(rows))
        print(f"audit d={d} matrices={count} symmetric assignments=0", flush=True)
        check(count > 0)


if __name__ == "__main__":
    search(collect())
    print("AUDIT PASS")
