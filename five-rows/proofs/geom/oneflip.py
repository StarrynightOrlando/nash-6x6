"""Check 45 fixed implications for the one-flip theorem. Python 3 standard library.
No SAT solver or floating point. The small names are abstract labels, not n.
A name such as "2345a" means a 5-set of five distinct labels in sorted order.
A signed name such as "-2356" specifies the sign of a sorted 4-by-4 minor.
"""
from itertools import chain, combinations, product

# Each line: forced positives, normalized minor signs, groups requiring two.
RULES = [
    ("W0", "02356 02378 2356a 2367a 2378a 5678a 2389a 02389",
     "-2356 +2367 -2378 +5678", ("06789 6789a 0679a 0789a",)),
    ("W1", "02345 03478 04578 2345a 2378a 4578a 2389a 02389",
     "+2345 +3478 -4578 -2378",
     ("0134a 1234a 01234", "0189a 1289a 01289", "0139a 1239a 01239")),
    ("B0", "03456 2356a 0145a 1245a", "+3456 -2356",
     ("0156a 1256a 01256", "01345 12345 01235")),
    ("B1", "03456 2345a 3467a 0145a 1245a", "+3456 +2345 -3467",
     ("0134a 1234a 0123a",)),
]


def clauses(F):
    """Emit equal-sign and both-sign constraints from positive circuits."""
    for f in F:
        assert len(f) == 5 and ''.join(sorted(set(f))) == f
        yield 'equal', [(f[:i]+f[i+1:], (-1)**i) for i in range(5)]
    for T in combinations(sorted(set(''.join(F))), 3):
        for f in F:
            yield 'both', [(''.join(sorted(T+(j,))), (-1)**sum(x > j for x in T))
                           for j in f if j not in T]


def contradiction(F, signs):
    """Deterministic unit propagation. An unresolved system returns False."""
    constraints = list(clauses(F))
    known = {w[1:]: (1 if w[0] == '+' else -1) for w in signs.split()}
    while True:
        before = len(known)
        for mode, terms in constraints:
            fixed = {known[s]*p for s, p in terms if s in known}
            free = [(s,p) for s,p in terms if s not in known]
            if mode == 'equal':
                if len(fixed) == 2:
                    return True
                if fixed:
                    for s,p in free:
                        known[s] = p*sum(fixed)
            else:
                if len(fixed) == 1 and not free:
                    return True
                if len(fixed) == 1 and len(free) == 1:
                    s,p = free[0]
                    known[s] = -p*sum(fixed)
        if before == len(known):
            return False


def main():
    if not __debug__:
        raise SystemExit("Run without -O.")
    total = 0
    for name, fixed, signs, groups in RULES:
        count = 0
        for picks in product(*(combinations(g.split(),2) for g in groups)):
            F = fixed.split()+list(chain.from_iterable(picks))
            assert len(F) == len(set(F))
            if not contradiction(F, signs):
                raise ValueError(f'not certified: {name} {picks}')
            count += 1
        print(name, count, 'sign contradictions')
        total += count
    assert total == 45
    print('OK', total, 'branches')


if __name__ == '__main__':
    main()
