"""A uniform single-bistellar-move upper bound for the compact seven-anchor
family, n even >=8. Enumerate only n=8,10,12,14 and the finite core tests.
All deductions use exact incidence; no graph package or optimization."""
from compact7_packing import facet,old_test
from itertools import combinations as choose
from collections import Counter,defaultdict

def unpack(source,n):
    a={'p':n+3,'z':n+4}
    return frozenset(a[x] if x in a else int(x) for x in source)

fixed='012357 012567 025678 01278z 0137pz 013456 01345z 01346z 01456z 0345pz 0456pz 123456 12346z 234567 234578 2346pz 245678'.split()
names='ABCDEFGHIJKLMNOPQ'
cases=dict(
 B=['DEFHJKOPQ 123567','BDEFHJKOPQ'],
 G=['ACDEILMOQ','ACDEIOPQ 13456z','ACDEGKLOPQ'],
 I=['ACDEGOPQ 01256z 13456z'],
 M=['ACDEFJKOQ 01246z 1234pz'],
 N=['ACDEFHJKP 234678 345678'])
base=['ACDEFHJKOPQ','ACDEHJKLOPQ']
cycle='01567 01357 12357 12356 1236z 0126z 01267'.split()
blocks='1345z 1346z 23456 234pz 456pz'.split()
def chains(n,x):
    z=n+4
    W=[(0,3,5,7,8,9) if x==0 else (1,2,3,7,8,9),(x,3,7,8,9,10)]
    W.extend((x,j,j+1,j+2,j+3,j+4) for j in range(7,z-3))
    W.append((x,2,z-3,z-2,z-1,z))
    W.append((x,2,6 if x==0 else 3,z-2,z-1,z))
    assert len(W)==n-2
    return [frozenset(w) for w in W]
def shape(n):
    rows=[frozenset(x) for x in choose(range(n+5),5)]
    return {f for f in rows if facet(f,n)}
def clique(W,F):return {W-{i} for i in W if W-{i} in F}
def parse(pack,T,n):
    w,*other=pack.split()
    return [T[x] for x in w]+[unpack(t,n) for t in other]
def packtest(groups,F):
    used=set();bound=0
    for g in groups:
        q=clique(g,F)
        assert len(q)>=3 and not (used&q)
        used.update(q);bound+=len(q)-2
    return used,bound
def examine(n):
    z=n+4
    T={x:unpack(w,n) for x,w in zip(names,fixed)}
    dyn=[chains(n,x) for x in range(2)]
    F=shape(n);W=set(range(n+5))
    assert len(F)==(n+1)*(n+2)
    U=Counter(f|{x} for f in F for x in W-f)
    large={u for u,k in U.items() if k>=3}
    assert large==set(T.values())|set(dyn[0])|set(dyn[1]) and len(large)==2*n+13
    assert all(U[u]==3 for u in large)
    assert len({p for f in F for p in choose(sorted(f),2)})==(n+5)*(n+4)//2
    for P in base:
        for i in (0,1):
            for j in (0,1):
                _,b=packtest(parse(P,T,n)+dyn[0][i::2]+dyn[1][j::2],F)
                assert b==n+9
    assert set(T)-set(base[0]+base[1])==set(cases)
    even=dyn[0][::2]+dyn[1][::2]
    summary={}
    for x,rows in cases.items():
        w=T[x];F1=F^{w-{p} for p in w}
        assert len(F1)==len(F)
        scores=[];cover=set(F1)
        for row in rows:
            used,b=packtest(parse(row,T,n)+even,F1)
            assert b>=n+8
            scores.append(b)
            cover&=used
        if x in 'IMN':assert max(scores)>=n+9
        if x=='B':
            forced=[unpack(s,n) for s in cycle]
            assert set(forced)<=F1-cover
            assert len(forced)==7 and all(len(a&b)==4 for a,b in zip(forced,forced[1:]+forced[:1]))
        if x=='G':
            forced=[unpack(s,n) for s in blocks]
            assert set(forced)<=F1-cover
            remainder=[f-{3,4,z} for f in forced]
            assert remainder==[{1,5},{1,6},{2,5,6},{2,z-1},{5,6,z-1}]
        summary[x]=scores
    print("n",n,"facets",len(F),"triangles",len(large),"regular demand",n+9,"case demands",summary)
if __name__=='__main__':
    if not __debug__:raise SystemExit('Run with assertions enabled')
    for n in (8,10,12,14):examine(n)
