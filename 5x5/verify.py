"""Finite checks for the 5 x 5 draft. Python >= 3.10, standard library only.

Faces are integer masks. Bits of the omission matrix instead name columns.
No classification data are read. Run 'python3 verify.py' in this directory.
"""
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, permutations, product


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


@cache
def sub(mask, size):
    atoms = [1 << j for j in range(mask.bit_length()) if mask & (1 << j)]
    return tuple(map(sum, combinations(atoms, size)))


def incidence(family, size):
    result = defaultdict(list)
    for f in family:
        for face in sub(f, size):
            result[face].append(f)
    return result


def completions(n, ring):
    """Root 0 has a bipyramid link, with poles 1,2 and ring starting at 3."""
    ground = (1 << n) - 1
    seed = tuple(1 | pole | (8 << k) | (8 << ((k + 1) % ring))
                 for k in range(ring) for pole in (2, 4))
    pool = set(sub(ground ^ 1, 4))
    through = {t: set(fs) for t, fs in incidence(pool, 3).items()}

    def grow(family, available, boundary):
        if not boundary:
            vertices = incidence(family, 1)
            edges = incidence(family, 2)
            if len(vertices) != n or len(edges) != len(family) + n:
                return
            if all(len(fs) == 2 * sum(bool(x & e) for e in edges) - 4
                   for x, fs in vertices.items()):
                yield family
            return
        if len(family) >= n * (n - 3) // 2:
            return
        t = min(boundary, key=lambda s: len(through[s] & available))
        for new in through[t] & available:
            faces = set(sub(new, 3))
            left = available - {new}
            for closed in faces & boundary:
                left -= through[closed]
            yield from grow(family + (new,), left, boundary ^ faces)

    yield from grow(seed, pool, {f ^ 1 for f in seed})


def representative(family):
    """Refine by edge multiplicities and individualize tied vertices.

    A key is always an actual relabeling of the entire family. No two
    nonisomorphic complexes can be merged even if refinement is weak.
    """
    mult = Counter(e for f in family for e in sub(f, 2))

    def refine(partition):
        while True:
            new = []
            for group in partition:
                groups = defaultdict(list)
                for x in group:
                    code = tuple(tuple(sorted(mult[x | y] for y in g if y != x))
                                 for g in partition)
                    groups[code].append(x)
                new.extend(tuple(groups[c]) for c in sorted(groups))
            if len(new) == len(partition):
                break
            partition = new
        ties = [(len(g), i) for i, g in enumerate(partition) if len(g) > 1]
        if not ties:
            image = {g[0]: 1 << i for i, g in enumerate(partition)}
            return tuple(sorted(sum(image[x] for x in sub(f, 1)) for f in family))
        _, i = min(ties)
        g = partition[i]
        return min(refine(partition[:i] + [(x,), tuple(y for y in g if y != x)]
                          + partition[i+1:]) for x in g)

    return refine([tuple(incidence(family, 1))])


def bipartite(neighbors, removed):
    """Two-color every component of the remaining tetrahedron graph."""
    color = [-1] * len(neighbors)
    for i in removed:
        color[i] = 2
    for start in range(len(color)):
        if color[start] != -1:
            continue
        color[start] = 0
        queue = [start]
        for i in queue:
            for j in neighbors[i]:
                if color[j] == color[i]:
                    return False
                if color[j] == -1:
                    color[j] = 1 - color[i]
                    queue.append(j)
    return True


def markings(family, n):
    neighbors = [[j for j, b in enumerate(family) if (a & b).bit_count() == 3]
                 for a in family]
    require(all(len(row) == 4 for row in neighbors), "bad triangle incidence")
    for u in range(3 if n == 8 else 5):
        for removed in combinations(range(len(family)), u):
            if bipartite(neighbors, removed):
                yield tuple(family[j] for j in removed)


def records(family, marked):
    """All column orders, retaining each local label's tetrahedron count."""
    vertices = incidence(family, 1)
    for order in permutations(marked):
        yield tuple(sorted((sum(1 << j for j, t in enumerate(order) if t & x),
                            len(star)) for x, star in vertices.items()))


def local():
    allowed = defaultdict(set)
    histograms = Counter()
    for n in (8, 9):
        families = set()
        for ring in ((4,) if n == 8 else (4, 6)):
            total = 0
            part = set()
            for family in completions(n, ring):
                total += 1
                part.add(representative(family))
            families.update(part)
            print(f"n={n} ring={ring} completions={total} keys={len(part)}")
        print(f"n={n} union={len(families)}")
        counts, tested, types = Counter(), Counter(), defaultdict(set)
        for family in sorted(families):
            v = len(family)
            for marked in markings(family, n):
                u = len(marked)
                counts[u, v] += 1
                if n == 8:
                    require(v == 16, "unexpected eight-vertex link")
                    continue
                require(u >= 3, "nine-vertex link with fewer than three omissions")
                if u == 3:
                    mult = Counter(x for t in marked for x in sub(t, 1))
                    zero = [x for x in sub(511, 1) if not mult[x]]
                    require(all(any(a & t and b & t for t in family)
                                for a, b in combinations(zero, 2)), "nonedge at zero")
                    h = tuple(sum(mult[x] == j for x in sub(511, 1))
                              for j in range(4))
                    require(h[0] >= 3 and h[1] <= 1 and h[2] >= 3, "bad histogram")
                    histograms[h] += 1
                # Only the complete graph uses this deletion bound.
                if v + u >= 24:
                    tested[u] += 1
                    types[u].add(family)
                    for pairs in records(family, marked):
                        allowed[tuple(a for a, b in pairs)].add(pairs)
        print("markings (u,v):", dict(sorted(counts.items())))
        if n == 9:
            print("histograms for u=3:", dict(sorted(histograms.items())))
            for u in (3, 4):
                print(f"after deletion u={u} keys={len(types[u])} markings={tested[u]}")
    return allowed


def roots(allowed):
    """Choose the minimum sorted signature under permutations of low columns."""
    for sig in sorted(allowed):
        d = max(sig).bit_length()
        if all(sig <= tuple(sorted(sum(1 << p[j] for j in range(d) if x & (1 << j))
                                   for x in sig))
               for p in permutations(range(d))):
            yield sig


@cache
def project(row, other):
    return sum(1 << k for k, bit in enumerate(sub(row, 1)) if other & bit)


def projection(rows, i):
    return tuple(sorted(project(rows[i], x) for j, x in enumerate(rows) if i != j))


def subprofiles(allowed):
    """All submultisets, including multiplicities, indexed by row weight."""
    small = defaultdict(set)
    for sig in allowed:
        d = max(sig).bit_length()
        for k in range(10):
            small[d].update(combinations(sig, k))
    return small


def matrices(sig, small):
    d = max(sig).bit_length()
    width = 8 - d
    high_rows = [[h for h in range(1 << width) if x.bit_count() + h.bit_count() >= d
                  and (d == 3 or x.bit_count() + h.bit_count() == 4)] for x in sig]

    def extend(rows, counts):
        t = len(rows) - 1
        if t == 9:
            columns = {tuple(x & b != 0 for x in rows) for b in sub(255, 1)}
            if len(columns) == 8:
                yield rows
            return
        for h in high_rows[t]:
            x = sig[t] | (h << d)
            if t and sig[t] == sig[t-1] and x < rows[-1]:
                continue
            # Higher columns in descending lexicographic order (bit d first).
            if any((h >> k) & 3 == 2 and
                   all((z >> (d+k)) & 3 in (0, 3) for z in rows)
                   for k in range(width - 1)):
                continue
            new = [a + ((h >> k) & 1) for k, a in enumerate(counts)]
            if any(a > 5 or a + 8 - t < 5 for a in new):
                continue
            more = rows + (x,)
            if all(projection(more, i) in small[r.bit_count()]
                   for i, r in enumerate(more) if r.bit_count() <= 4):
                yield from extend(more, new)

    yield from extend(((1 << d) - 1,), [0] * width)


def options(rows, i, allowed):
    """The j-th coordinate counts facets through i,j. Ignore the diagonal."""
    groups = defaultdict(list)
    for j, row in enumerate(rows):
        if j != i:
            groups[project(rows[i], row)].append(j)
    for record in allowed[projection(rows, i)]:
        choices = [set(permutations(b for a, b in record if a == tag))
                   for tag in groups]
        for blocks in product(*choices):
            vector = [0] * 10
            for indices, values in zip(groups.values(), blocks):
                for j, value in zip(indices, values):
                    vector[j] = value
            yield tuple(vector)


def compatible(rows, allowed):
    """Arc consistency is only necessary. An empty domain is conclusive."""
    domains = {i: set(options(rows, i, allowed))
               for i, row in enumerate(rows) if row.bit_count() <= 4}
    while True:
        size = sum(map(len, domains.values()))
        for i, j in permutations(domains, 2):
            possible = {v[j] for v in domains[i]}
            domains[j] = {v for v in domains[j] if v[i] in possible}
            if not domains[j]:
                return False
        if sum(map(len, domains.values())) == size:
            return True


def global_check(allowed):
    small = subprofiles(allowed)
    print(f"signatures={len(allowed)} records={sum(map(len, allowed.values()))}")
    for d in (3, 4):
        starts = [s for s in roots(allowed) if max(s).bit_length() == d]
        count = 0
        for sig in starts:
            for rows in matrices(sig, small):
                count += 1
                require(not compatible(rows, allowed), f"unresolved matrix {rows}")
        print(f"d={d} roots={len(starts)} matrices={count} survivors=0")
        require(count > 0, "empty search")


if __name__ == "__main__":
    global_check(local())
    print("PASS")
