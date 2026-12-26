"""Check every q=2 signed record for the m=15, D=12 proof.

Usage: python -B check_twoholes15.py [directory]
The default input is work/d15 relative to the research root. This checker
analyzes saved output. Full coverage requires the signed-record enumeration.
No external libraries, solver, or arithmetic approximations are used.
"""
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
LABELS = frozenset(range(15))
EXPECTED = {
    0: Counter(discarded=282, five=50),
    2: Counter(),
    4: Counter(five=4, four=8, three=2),
    6: Counter(),
    8: Counter(),
}


def subsets(items, k):
    return (frozenset(s) for s in combinations(sorted(items), k))


def record(line, p):
    fields = line.split()
    assert fields[:4] == ['u', '8', 'p', str(p)] and len(fields) == 19
    cols = [tuple(map(int, a.split(','))) for a in fields[4:]]
    for support, minority in cols:
        assert 0 <= support < 256 and 0 <= minority < 256
        assert not minority & ~support
        assert not minority & ((1 << p)-1)
    # The unrecorded minority in a (4,1) row is never guessed.
    active = []
    odd = set()
    for j in range(8):
        f = frozenset(z for z in LABELS if cols[z][0] >> j & 1)
        m = frozenset(z for z in LABELS if cols[z][1] >> j & 1)
        assert (len(f),len(m)) == ((4,0) if j < p else (5,2))
        active.append(f)
        for t in subsets(f,3):
            if j < p or len((f-t)&m) == 1:
                odd.symmetric_difference_update([t])
    assert all(len(t)==3 for t in odd)
    return cols, active, odd


def check(line, p):
    cols, active, odd = record(line,p)
    Z = LABELS - set().union(*odd)
    outside = LABELS-Z
    classes = defaultdict(set)
    for z in outside:
        classes[cols[z]].add(z)
    r = sum(len(c)-1 for c in classes.values())
    if 2*len(Z)+r > 10:
        return 'discarded'
    assert len(Z) in (3,4,5)
    assert 2*len(Z)+r == 10
    if len(Z) == 5:
        return 'five'
    pairs = [frozenset(c) for c in classes.values() if len(c)>1]
    assert all(len(c)==2 for c in pairs)
    assert len(pairs) == r and all(cols[min(e)][0] for e in pairs)
    cores = [C for C in subsets(outside,6) if all(t in odd for t in subsets(C,3))]
    assert len(cores)==2
    C,D = cores
    assert C|D == outside
    assert set(subsets(C,3))|set(subsets(D,3)) == odd
    if len(Z)==4:
        assert len(C&D)==1
        h, = C&D
        for W in (C,D):
            P, = [e for e in pairs if e<=W]
            assert h not in P
            w, = [v for v in W-P-{h} if cols[v][0] and not cols[v][0]&~cols[h][0]]
            assert cols[w][0] != cols[h][0]
            # Extra data for checking an alternative argument.
            for t in W-P-{h,w}:
                assert P|{h,w,t} in active[p:]
        return 'four'
    assert not C&D
    for W in (C,D):
        P,Q = [e for e in pairs if e<=W]
        assert not P&Q
        for t in W-P-Q:
            assert P|Q|{t} in active[p:]
    return 'three'


def run(directory):
    totals = Counter()
    for p in range(0,9,2):
        src = directory / f'm15d12q2p{p}.txt'
        lines = src.read_text(encoding='ascii').splitlines()
        counts = Counter(check(line,p) for line in lines)
        assert counts == EXPECTED[p], (p,counts)
        print('p',p,'records',len(lines),'discarded',counts['discarded'],
              'five',counts['five'],'four',counts['four'],'three',counts['three'])
        totals.update(counts)
    assert sum(totals.values())==346
    print('All 346 records checked. The remaining cases use the geometric proof.')


if __name__=='__main__':
    if not __debug__:raise SystemExit('Run with assertions enabled')
    run(Path(sys.argv[1]) if len(sys.argv)>1 else ROOT/'work'/'d15')
