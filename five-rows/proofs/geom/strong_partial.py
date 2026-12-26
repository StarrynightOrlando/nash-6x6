"""Intermediate hypothesis: fixed first-side 7-core orientation, arbitrary Gale
vectors retaining the 7-core supports.  No SAT/LP dependency.  Python >=3.10.
"""
from pathlib import Path
from collections import defaultdict
from itertools import combinations as choose
import support_lift as geom
import core_lift as core

def configure_projection(n):
    # Only the Gale equations are needed. Do not construct the rank-6 GP list.
    geom.V=(1<<(n+5))-1
    geom.W3,geom.W4,geom.W5,geom.W6=[geom.sets(k) for k in range(3,7)]
    geom.W5_terms={f:tuple(geom.parity(f,a)*(f^a)for a in geom.bits(f)) for f in geom.W5}

def row(n):
    S=geom.getset(core.cert/f'strong_{n}.json')
    assert len(S)==n*n+2*n-8
    configure_projection(n)
    v=range(n+5)
    assert all(any(f&a for f in S)for a in geom.bits(geom.V))
    def labels(mask):return tuple(j.bit_length()-1 for j in geom.bits(mask))
    assert all(core.support(labels(f),v)for f in S)
    P,H=geom.possible_gale(S)
    Y=set()
    for f in P-S:
        assert not core.support(labels(f),v)
        for t in geom.bits(geom.V^f):Y.add(f|t)
    groups=defaultdict(set)
    for y in Y:
        t=labels(y)
        if t[4]<7:
            groups[-1].add(t[:5]+(min(7,t[5]),))
        else:
            groups[t[4]-7].add(t[:4])
    bounds=[]
    for j in range(-1,n-3):
        F=sorted(groups[j]);g=core.graph(F);parts=core.greedy(g)
        assert sorted(i for r in parts for i in r)==list(range(len(F)))
        assert all(g[i]>>k&1 for r in parts for i,k in choose(r,2))
        bounds.append(len(parts))
    assert set(groups)==set(range(-1,n-3))
    raw=len(S)+sum(bounds)
    goal=(n+6)*(n*n+2)//6
    print('n',n,'S',len(S),'possible',len(P),'forced',len(H),'external candidates',len(Y),flush=True)
    print('clique cover sizes',bounds)
    print('N6 before parity',raw,'after parity',raw//2*2,'target',goal,flush=True)
    assert raw<goal

if __name__=='__main__':
    if not __debug__:raise SystemExit('Run without -O')
    for n in (10,12):row(n)
    print('OK fixed-K 7-core extension')
