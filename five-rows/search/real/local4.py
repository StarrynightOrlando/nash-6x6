"""Verify the four-label deletion/contraction identity directly on integer lists.
Labels are zero-based. No randomness. Core checker requires FlagRecurrence.py. Optional examples load project data.
"""
from FlagRecurrence import pm,det,sgn
from itertools import combinations as choose, permutations
from collections import Counter
import json
from pathlib import Path
import sys


def orient(q):
    return pm(sum(i>j for i,j in choose(q,2)))


def signs(A):
    return {f:sgn(det([A[i] for i in f])) for f in choose(range(len(A)),len(A[0]))}


def arrays(obj):
    g=obj['G'];d=len(g[0])+1;m=len(g);V=tuple(range(m))
    assert d>=4 and m-d>=4 and all(len(r)==d-1 for r in g)
    assert all(type(x) is int for row in g for x in row)
    if 'K' in obj:
        p=obj['K']
        assert len(p)==m and len(p[0]) in (d,d+1) and all(len(row)==len(p[0]) for row in p)
        assert all(type(x) is int for row in p for x in row)
        x=signs([list(r)+[1] for r in p] if len(p[0])==d else p)
    else:
        assert len(obj['H'])==m and all(len(row)==m-d-1 for row in obj['H'])
        assert all(type(x) is int for row in obj['H'] for x in row)
        h=signs(obj['H'])
        x={s:pm(sum(s))*h[tuple(i for i in V if i not in s)] for s in choose(V,d+1)}
    return V,d,x,signs(g)


def minor(X,q):
    return orient(q)*X[tuple(sorted(q))]


def fixed(V,d,X,Y,q):
    # q may be freely chosen as an ordered tuple of four labels.
    O=tuple(i for i in V if i not in q)
    for k in (1,2,3):
        for table,r,which in ((X,d+1,0),(Y,d-1,1)):
            if r<k:continue
            combinations=[]
            for a in choose(range(4),k):
                p=tuple(q[i] for i in a)
                z=orient(p)
                if which:z*=pm(sum(a)+int(0 in a and 1 in a)+int(2 in a and 3 in a))
                combinations.append((p,z))
            for f in choose(O,r-k):
                old=0
                for p,z in combinations:
                    value=z*pm(sum(i>j for i in f for j in p))*table[tuple(sorted(f+p))]
                    if old and old!=value:return False
                    old=value
    return True


def pairs(V,d,X,Y,pivot=()):
    r=d-len(pivot)
    out=set()
    for f in choose(V,r):
        if len({pm(j)*minor(Y,f[:j]+f[j+1:]+pivot) for j in range(r)})>1:continue
        if len({minor(X,f+(i,)+pivot) for i in V if i not in f})==1:
            out.add(f)
    return out


def identity(V,d,X,Y,q,N=None):
    assert len(q)==len(set(q))==4 and set(q)<=set(V)
    assert fixed(V,d,X,Y,q)
    O=tuple(i for i in V if i not in q)
    if N is None:N=len(pairs(V,d,X,Y))
    a=len(pairs(O+q[:2],d,X,Y))
    b=len(pairs(O+q[2:],d,X,Y,q[:2]))
    C=pairs(O,d,X,Y,q[:2])
    z=0
    for f in C:
        j=next(i for i in O if i not in f)
        e=minor(X,f+(j,)+q[:2])*minor(X,f+q[:3])
        g=pm(len(f))*minor(Y,f[1:]+q[:2])*minor(Y,f+q[:1])
        z+=e==g
    assert N==a+b+len(C)-2*z,(q,N,a,b,len(C),z)
    return N,a,b,len(C),z


def test(obj,allsets=True):
    V,d,X,Y=arrays(obj)
    N=len(pairs(V,d,X,Y));assert N==obj['N']
    if not allsets:
        q=tuple(V[-4:])
        v=identity(V,d,X,Y,q,N)
        print(d,len(V)-d,'last quartet',q,'(N,delete,contract,both,Z)',v)
        return
    used=Counter();groups=set()
    for q in permutations(V,4):
        # The first exchangeability test already discards most cases.
        if not fixed(V,d,X,Y,q):continue
        groups.add(frozenset(q))
        v=identity(V,d,X,Y,q,N);used[v]+=1
    print(d,len(V)-d,'ordered',sum(used.values()),'unordered',len(groups),'values',used)


def audit():
    # c=d gives n=4 after two blocks. Arc parameter zero is allowed.
    from random import Random
    from FlagRecurrence import flags,histogram,total
    def concrete(K,G):
        d=len(K[0])-1
        scale=10**14
        def arc(x,degree):
            return [pm(j)*x**j*scale**(degree-j) for j in range(degree,-1,-1)]
        return dict(K=K+[arc(i,d) for i in range(4)],
                    G=G+[[pm(i)*v for v in arc(i^1,d-2)] for i in range(4)])
    fixtures=[(4,4,0,(2,2,0,2,1)),(4,5,0,(2,0,2,2,1)),
              (5,5,11,(6,4,2,2,1)),(5,6,0,(6,4,2,2,1)),
              (6,6,5,(4,0,4,2,1)),(6,7,0,(2,2,2,2,2))]
    for d,c,rep,want in fixtures:
        rng=Random(1704863+d*100+c)
        for t in range(rep+1):
            K=[[rng.randint(-31,31) for _ in range(d)]+[rng.randint(1,31)] for i in range(c)]
            G=[[rng.randint(-31,31) for _ in range(d-1)] for i in range(c)]
        H=histogram(c,d,flags(K),flags(G))
        obj=concrete(K,G)
        V,r,X,Y=arrays(obj)
        q=tuple(V[-4:])
        v=identity(V,r,X,Y,q)
        assert v==want and v[0]==total(H,d,2)
        assert v[1]==total(H,d,1)
        order=list(V);rng.shuffle(order)
        moved={tag:[obj[tag][i] for i in order] for tag in ('K','G')}
        q=tuple(order.index(i) for i in q)
        assert identity(*arrays(moved),q)==v
        moved['G'][q[0]]=[-x for x in moved['G'][q[0]]]
        assert not fixed(*arrays(moved),q)
        print('boundary sample d,c',d,c,'verified',v,'relabel and negative test passed')

if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    if '--examples' in sys.argv:
        here=Path(__file__).parent
        for s in ('six6_link','six8_link'):
            d=json.loads((here/(s+'.json')).read_text())
            test(d,False)
        sys.path.insert(0,str(here.resolve().parents[1]/'certificates'))
        from generate import arrays as build
        for n in (10,12):
            p,g=build(n)
            test(dict(K=p,G=g,N=n*n+4),False)
    if '--audit' in sys.argv:audit()
    for p in sys.argv[1:]:
        if not p.startswith('--'):test(json.loads(Path(p).read_text()))


