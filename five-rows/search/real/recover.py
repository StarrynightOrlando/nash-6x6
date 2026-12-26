"""Integer K/G certificate. Python standard library, no external solvers.
py recover.py walk6_missing.json --export
"""
from itertools import combinations as choose
from fractions import Fraction as Q
from pathlib import Path
from collections import Counter
import json
import sys


def determinant(mat):
    a = [list(row) for row in mat]
    d = len(a)
    sign, old = 1, 1
    for k in range(d - 1):
        p = next((x for x in range(k, d) if a[x][k]), None)
        if p is None:
            return 0
        if p != k:
            a[k], a[p] = a[p], a[k]
            sign *= -1
        for i in range(k + 1, d):
            for j in range(k + 1, d):
                num = a[i][j] * a[k][k] - a[i][k] * a[k][j]
                q, r = divmod(num, old)
                assert not r
                a[i][j] = q
        old = a[k][k]
    return sign*a[-1][-1]


def solve(matrix, target):
    size = len(matrix)
    a = [[Q(x) for x in row] + [Q(t)] for row, t in zip(matrix,target)]
    for j in range(size):
        p = next((k for k in range(j, size) if a[k][j]), None)
        if p is None:
            return None
        a[j],a[p] = a[p],a[j]
        div = a[j][j]
        a[j] = [x/div for x in a[j]]
        for k in range(size):
            if k != j and a[k][j]:
                a[k] = [x-a[k][j]*y for x,y in zip(a[k],a[j])]
    return [r[-1] for r in a]


def T(a):
    return [list(z) for z in zip(*a)]


def facets(K,G):
    m = len(K); labels = range(m)
    d = len(K[0])
    assert len(G)==m and all(len(v)==d for v in K) and all(len(v)==d-1 for v in G)
    assert all(type(x) is int for v in K+G for x in v)
    H = [v+[1] for v in K]
    A = {a: determinant([H[i] for i in a]) for a in choose(labels,d+1)}
    B = {a: determinant([G[i] for i in a]) for a in choose(labels,d-1)}
    assert min(map(abs,A.values())) > 0 and min(map(abs,B.values())) > 0
    F = set(); C = set()
    for f in choose(labels,d):
        sides = {((-1)**sum(h>x for h in f) * A[tuple(sorted(f+(x,)))]) > 0 for x in labels if x not in f}
        deps = {((-1)**j*B[f[:j]+f[j+1:]]) > 0 for j in range(d)}
        if len(sides)==1: F.add(f)
        if len(deps)==1: C.add(f)
    return F,C,min(map(abs,A.values())),min(map(abs,B.values()))


def payoffs(K,G,I,J):
    # Slacks over a polar translated by the full barycenter.
    # A simplex section of nonnegative dependencies realizes the other polytope directly.
    d = len(I); m = len(K)
    D = T([G[i]+[1] for i in I])
    w = solve(D,[0]*(d-1)+[1]); assert w and min(w)>0
    sums = list(map(sum,T(K)))
    V = [[m*x-y for x,y in zip(row,sums)] for row in K]
    H = T([V[i] for i in I])
    At = []; Bt = []
    for j in J:
        a = solve(D,G[j]+[1])
        At.append([x/y for x,y in zip(a,w)])
        b = solve(H,V[j]); assert sum(b)<1
        Bt.append([x/(sum(b)-1) for x in b])
    def positive(X):
        offset = 1-min(x for row in X for x in row)
        return [[x+offset for x in row] for row in X]
    return positive(T(At)),positive(T(Bt))


def normalize(a):
    return [v/sum(a) for v in a]


def supports(A,B):
    BT = T(B)
    def indifference(M,R,C):
        # Last variable is the payoff in the selected rows.
        u = solve([[M[i][j] for j in C]+[-1] for i in R]+[[1]*len(C)+[0]], [0]*len(R)+[1])
        if u is None or min(u[:-1])<=0:
            return None
        p = [sum(M[i][j]*v for j,v in zip(C,u[:-1])) for i in range(len(M))]
        assert all(p[i]==u[-1] for i in R) and sum(u[:-1])==1
        if max(p)>u[-1]:
            return None
        assert sum(v==u[-1] for v in p)==len(R)
        return u[:-1]
    d = len(A); n = len(BT)
    for k in range(1,min(d,n)+1):
        for R in choose(range(d),k):
            for C in choose(range(n),k):
                x = indifference(BT,C,R)
                if x:
                    y = indifference(A,R,C)
                    if y:
                        yield dict(rows=R,columns=C,x=x,y=y)


def check(obj, full=True):
    K,G = obj["K"],obj["G"]; m=len(K); d=len(K[0]); n=m-d
    F,C,detK,detG=facets(K,G)
    S = F & C
    assert S and len(S)%2==0
    for name,val in [('n',n),('N',len(S)),('fK',len(F)),('fG',len(C))]:
        assert obj.get(name,val)==val,(name,val)
    I = min(S);J = tuple(j for j in range(m) if j not in I)
    A,B = payoffs(K,G,I,J)
    edge = set().union(*(set(choose(f,2)) for f in F))
    missing = sorted(set(choose(range(m),2))-edge)
    degrees = [sum(i in f for f in F) for i in range(m)]
    marks = [sum(i in f for f in S) for i in range(m)]
    covers = [(i,j) for i,j in choose(range(m),2) if all(i in f or j in f for f in F)]
    sm = [(i,j) for i,j in choose(range(m),2) if all(i in f or j in f for f in S)]
    print('K,G,N',len(F),len(C),len(S),'det-min',detK,detG,'missing',missing,'degrees',degrees,'marked',marks,'cover-all',covers,'cover-selected',sm)
    ret=dict(row_labels=I,column_labels=J,missing=missing,N=len(S),A=A,B=B,selected=sorted(S))
    if full:
        e=list(supports(A,B))
        A_sets = {tuple(sorted(set(I)-{I[k] for k in t['rows']}|{J[k] for k in t['columns']})) for t in e}
        assert len(e)==len(S)-1 and A_sets==S-{I}
        print('Actual equilibria:',len(e),sorted(Counter(len(t['rows']) for t in e).items()))
        ret.update(equilibria=e)
    return ret


if __name__=='__main__':
    assert __debug__
    for s in sys.argv[1:]:
        if s.startswith('--'):continue
        p=Path(s)
        print(p)
        out=check(json.loads(p.read_text(encoding="utf-8-sig")), '--fast' not in sys.argv)
        if '--export' in sys.argv:
            p.with_suffix('.game.json').write_text(json.dumps(out,default=str,indent=2),encoding='utf-8')
