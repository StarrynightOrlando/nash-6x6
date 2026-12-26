"""Independent direct verifier. Only Python's standard library is needed.
Without arguments, verify all four reduced witnesses in this folder.
No positivity, parity, missing-edge or support-count facts are assumed.
"""
from pathlib import Path
from itertools import combinations as choose
from collections import Counter
import json
import sys

def determinant(rows):
    a = [r[:] for r in rows]
    prev = orientation = 1
    for j in range(len(a)-1):
        p = next((p for p in range(j, len(a)) if a[p][j]), None)
        if p is None:
            return 0
        if p != j:
            a[j], a[p] = a[p], a[j]
            orientation *= -1
        for r in range(j+1, len(a)):
            for c in range(j+1, len(a)):
                new = a[r][c]*a[j][j] - a[r][j]*a[j][c]
                assert new % prev == 0
                a[r][c] = new // prev
        prev = a[j][j]
    return orientation * a[-1][-1]

def direct(path):
    d = json.loads(path.read_text(encoding="utf-8-sig"))
    K, G = d["K"], d["G"]
    m = len(K)
    assert m == len(G) and m >= 9 and m % 2 == 1
    assert all(len(r) == 4 for r in K) and all(len(r) == 3 for r in G)
    assert all(type(v) is int for row in K + G for v in row)
    V = range(m)
    for r in choose(V, 5):
        assert determinant([K[i]+[1] for i in r])
    for r in choose(V, 3):
        assert determinant([G[i] for i in r])
    # Compute an oriented homogeneous supporting form on each tetrahedron.
    H, positive = {}, set()
    for t in choose(V, 4):
        T = [K[i]+[1] for i in t]
        H[t] = [(-1)**j*determinant([r[:j]+r[j+1:] for r in T]) for j in range(5)]
        c = [(-1)**j * determinant([G[i] for i in t if i != t[j]]) for j in range(4)]
        if min(c) > 0 or max(c) < 0:
            positive.add(t)
    def count(labels):
        facets, marked, used = 0, 0, set()
        for t in choose(labels, 4):
            h = H[t]
            signs = set()
            for i in labels:
                if i not in t:
                    value = h[4] + sum(h[p]*K[i][p] for p in range(4))
                    assert value
                    signs.add(value > 0)
                    if len(signs) == 2:
                        break
            if len(signs) == 1:
                used.update(t)
                facets += 1
                marked += t in positive
        assert used == set(labels)
        return facets, marked
    F, N = count(V)
    singles = [count([i for i in V if i != j]) for j in V]
    losses = Counter()
    for r in choose(V, 2):
        f, new = count([i for i in V if i not in r])
        losses[N-new] += 1
    assert N == (m-3)**2//2 and N == d['N'] and F == d['facets']
    assert 2*(m-4) < min(losses) == d['loss']
    assert sum(losses.values()) == m*(m-1)//2
    assert all(f < (m-1)*(m-4)//2 for f, _ in singles)
    print(path.name, 'n', m-4, 'F', F, 'N', N, 'true equilibria', N-1,
          'max after two deletions', N-min(losses), 'histogram', sorted(losses.items()))
if __name__ == '__main__':
    assert __debug__, 'Use python without -O'
    for path in (map(Path,sys.argv[1:]) if sys.argv[1:] else sorted(Path(__file__).parent.glob('unit*_small.json'))):
        direct(path)
