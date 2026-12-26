"""Independent D=12 exclusion at m=17, q=0 or 1.

Uses only signed single-column and pair balances, row capacities, z<=q
and absence of identical three-row supports when q=0.  No actual ridge,
triple incidence, or multiple-support charge conditions are imposed.
No compiled solver or external data.  Run with Python 3.10+ without -O.
"""

from collections import Counter
from itertools import combinations, product
from time import process_time

M = 17


def check(q, p):
    """Enumerate all prefixes of columns of weight at most three."""
    assert (q, p) in EXPECTED
    u = 12 - 2*q
    # Row order 32+, 32-, 41+, 41-.  Symbols 0,1,2 denote
    # absent, marked degree three, marked degree four, respectively.
    sign = ((1,)*((u-p)//2) + (-1,)*((u-p)//2)
            + (1,)*(p//2) + (-1,)*(p//2))
    four = tuple(i >= u-p for i in range(u))
    links = frozenset(i for i in range(1, u)
                      if (sign[i], four[i]) == (sign[i-1], four[i-1]))

    def layer(weight):
        for support in combinations(range(u), weight):
            alphabet = [(1,) if four[i] or weight == 2 else (1, 2)
                        for i in support]
            for data in product(*alphabet):
                if sum(sign[i] for i, a in zip(support, data) if a == 1):
                    continue
                col = [0]*u
                for i, a in zip(support, data):
                    col[i] = a
                yield tuple(col)

    def supports(col):
        return tuple(i for i, a in enumerate(col) if a)

    small = []
    for weight in ((0, 2, 3) if q else (3,)):
        small.extend(sorted(layer(weight), reverse=True))
    count = len(small)
    pos = list(map(supports, small))

    def pair(x, y):
        if not q and pos[x] == pos[y]:
            return False
        return sum(sign[i] * (1 if four[i] or small[x][i] != small[y][i]
                              else -1 if small[x][i] == 2 else 0)
                   for i in pos[x] if small[y][i]) == 0

    # A bitset of allowed later columns, including x itself where possible.
    allowed = [sum(1 << y for y in range(x, count) if pair(x, y))
               for x in range(count)]
    low = sum(1 << x for x in range(count) if len(pos[x]) < 3)
    equal = [frozenset(i for i in links if col[i-1] == col[i]) for col in small]
    inv = [frozenset(i for i in links if col[i-1] < col[i]) for col in small]
    incidence = [[sum(1 << j for j, v in enumerate(small) if v[i] == a)
                  for i in range(u)] for a in range(3)]
    demand = [None, [4 if f else 2 for f in four], [0 if f else 3 for f in four]]
    stack = []
    depth = Counter()
    ends = Counter()
    upper = None

    def prepare_high():
        # No upper size estimate is assumed. The residual state checks
        # its degree bound before consulting these tables.
        return high_masks([v for w in range(4, 9-p) for v in layer(w)],
                          small, pos, four, sign)

    def extendible(left, total):
        # The largest residual column can use at most this many rows.
        nonlocal upper
        maxweight = total - 4*(left-1)
        if not (q == 0 and left > 0 and 4 <= maxweight <= 8-p):
            raise AssertionError(('unexpected terminal prefix', q, p, left, total))
        if upper is None:
            upper = prepare_high()
        groups, degrees, mates = upper
        # Different weight masks have disjoint support.
        available = sum(degrees[4:maxweight+1])
        for x in stack:
            available &= mates[x]
        for a in (1, 2):
            for i, needed in enumerate(demand[a]):
                if not needed:
                    available &= ~groups[a][i]
                elif needed > left:
                    return False
        # No mutual compatibility or ordering among high columns is required.
        return all(not needed or (available & groups[a][i])
                   for a in (1, 2) for i, needed in enumerate(demand[a]))

    def visit(pool, total, ties):
        n = len(stack)
        depth[n] += 1
        left = M-n
        if total >= 4*left:
            ends[n] += 1
            if extendible(left, total):
                raise AssertionError(('unexcluded prefix', q, p, stack))
        # Even when the prefix can end now, try every longer prefix.
        cand = pool & low if q and not n else pool & ~low
        while cand:
            bit = cand & -cand
            cand -= bit
            x = bit.bit_length()-1
            if inv[x] & ties:
                continue
            nxt = pool & allowed[x]
            for i in pos[x]:
                a = small[x][i]
                demand[a][i] -= 1
                assert demand[a][i] >= 0
                if not demand[a][i]:
                    nxt &= ~incidence[a][i]
            stack.append(x)
            visit(nxt, total-len(pos[x]), ties & equal[x])
            stack.pop()
            for i in pos[x]:
                demand[small[x][i]][i] += 1

    visit((1 << count)-1, 5*u-p, links)
    print('q', q, 'p', p, 'small columns', count, 'depths',
          [depth[i] for i in sorted(depth)], 'ends', dict(sorted(ends.items())),
          'survivors 0', flush=True)
    assert (count, max(depth), dict(ends)) == EXPECTED[q, p]


def high_masks(high, small, pos, four, sign):
    """Make row masks for high columns and enforce exact signed pair balances.

    For a fixed small column x, states[t] consists of the high columns whose
    partial pair sum with x equals t. A shared 41 position contributes +sign.
    On a 32 row, unequal nonzero symbols give +sign, two 2s give -sign.
    """
    u = len(four)
    width = (len(high)+7)//8
    groups = [[bytearray(width) for i in range(u)] for a in range(3)]
    degrees = [bytearray(width) for w in range(u+1)]
    for j, col in enumerate(high):
        bit = 1 << (j % 8)
        degrees[u-col.count(0)][j//8] |= bit
        for i, a in enumerate(col):
            groups[a][i][j//8] |= bit
    degrees = [int.from_bytes(b, 'little') for b in degrees]
    groups = [[int.from_bytes(b, 'little') for b in line] for line in groups]
    full = (1 << len(high))-1

    def compatible(x):
        states = {0: full}
        for i in pos[x]:
            a = small[x][i]
            plus = groups[1 if four[i] else 3-a][i]
            minus = groups[2][i] if a == 2 else 0
            neutral = full ^ (plus | minus)
            nxt = {}
            for s, candidates in states.items():
                for delta, mask in ((0, neutral), (sign[i], plus), (-sign[i], minus)):
                    target = s + delta
                    nxt[target] = nxt.get(target, 0) | (mask & candidates)
            states = nxt
        return states[0]

    return groups, degrees, [compatible(x) for x in range(len(small))]


# Small column count, greatest visited depth and number of possible prefixes
# before filtering potential high columns. These are comparison checks only.
EXPECTED = {
    (0, 0): (580, 12, {8: 13987, 9: 3813, 10: 669, 11: 84, 12: 8}),
    (0, 2): (420, 12, {10: 993, 11: 170, 12: 16}),
    (0, 4): (296, 12, {12: 8}),
    (0, 6): (200, 12, {}),
    (0, 8): (124, 8, {}),
    (1, 0): (346, 11, {}),
    (1, 2): (242, 12, {}),
}


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled')
    start = process_time()
    for q, p in EXPECTED:
        check(q, p)
    print('Verified m=17, D=12, q=0 or 1. CPU seconds', round(process_time()-start, 3))
