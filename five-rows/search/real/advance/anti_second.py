"""Second finite proof. No imports from anti.py or strong.py.
Read the two seven-row literals, use own integer minors, enumerate occupied
blocks explicitly, and compute every coefficient by Vandermonde's identity.
"""
from pathlib import Path
from functools import lru_cache
from itertools import combinations as C,product as Cartesian
from collections import Counter
from math import comb,prod
import ast


def tables():
    p=Path(__file__).resolve().parents[3]/'certificates'/'strong.py'
    T=ast.parse(p.read_text(encoding='utf-8-sig'))
    D={s.targets[0].id:ast.literal_eval(s.value) for s in T.body if isinstance(s,ast.Assign)
       and isinstance(s.targets[0],ast.Name) and s.targets[0].id in ('K','G')}
    return D['K'],D['G']


K,G=tables()
O=tuple(range(7))
def sign(t):return 1 if t>0 else -1
def parity(j):return (-1)**j


def det(A):
    if not A:return 1
    n=len(A)
    return sum(parity(i)*v*det([row[:i]+row[i+1:] for row in A[1:]]) for i,v in enumerate(A[0]) if v)


@lru_cache(None)
def km(H):
    n=len(H)
    d=det([K[i][:n] for i in H])
    assert d
    return sign(d)


def sample_rows():
    # r=10 supplies every word length <=4 as a subsequence in parameter order.
    size=11**7;scale=10**6*11**15
    g=list(G)
    for i in (2,3):g[i]=(-1,)+tuple(x*scale**4 for x in G[i][1:])
    for i in range(10):
        x=i+1;b=parity(x)
        row=(-size*b-x**3,x**2*scale*size,-x*scale**2*size,scale**3*size)
        g.append(tuple(b*y for y in row))
    return g


sample=sample_rows()
@lru_cache(None)
def gm(H):
    d=det([sample[i] for i in H])
    assert d
    return sign(d)


@lru_cache(None)
def positive(H,b):
    f=list(H)
    p=7
    for v in b:
        if parity(p)!=v:p+=1
        f.append(p);p+=1
    return len({parity(i)*gm(tuple(f[:i]+f[i+1:])) for i in range(5)})==1


def acceptance(V):
    R=Counter()
    for a in range(1,6):
        for H in C(V,a):
            A={km(H+(i,))*km(H) for i in V if i not in H}
            if len(A)==2:continue
            e=next(iter(A)) if A else 1
            for b in Cartesian((-1,1),repeat=5-a):
                if positive(H,b):R[e,b]+=1
    return R


def shapes(breaks,accept):
    # Occupied full blocks are explicitly listed, with no intervening empty
    # blocks. In a pair of entries -1 marks a deleted position, 0 an omitted
    # label, and 1 a selected label.
    h=len(breaks);out=Counter()
    for num in range(5):
        for chosen in Cartesian(((0,1),(1,0),(1,1)),repeat=num):
            cost=sum(a+b for a,b in chosen)
            if cost>4:continue
            for splits in Cartesian(range(num+1),repeat=h):
                if tuple(sorted(splits))!=splits:continue
                sizes=[splits[i]-((splits[i-1]) if i else 0) for i in range(h)]
                sizes+=[num-(splits[-1] if h else 0)]
                for marked in Cartesian((0,1),repeat=h):
                    if cost+sum(marked)>4:continue
                    for e in (-1,1):
                        word=[];added=[];j=0;ok=True
                        for i,q in enumerate(sizes):
                            z=int(parity(len(word))==e)
                            for left,right in chosen[j:j+q]:
                                if not left and parity(len(word))!=e:ok=False
                                if not right and parity(len(word)+left)!=e:ok=False
                                if right:word.append(-1)
                                if left:word.append(1)
                                z+=int(parity(len(word))==e)
                            j+=q
                            added.append((q,z))
                            if i<h:
                                if marked[i]:word.append(breaks[i])
                                elif parity(len(word))!=e:ok=False
                        if not ok:continue
                        assert sum(max(0,z-1) for q,z in added)<=2 and all(q+1-z<=3 for q,z in added)
                        out[tuple(added)]+=accept[e,tuple(word)]
    return {k:v for k,v in out.items() if v}


def factor(q,z,u,k):
    if u<3:
        if k:return 0
        if not z:return int(u==q)
        if u<q:return 0
        return comb(u-q+z-1,z-1)
    if not z or k>=z:return 0
    return comb(3-q+z-1,z-1-k)


def verify():
    stats=Counter();maximum=0;minimum=99999
    cases=[(O,(),True)]+[(O,x,False) for x in Cartesian((-1,1),repeat=2)]
    cases+=[(h,(x,),False) for h in C(O,6) for x in (-1,1)]
    cases+=[(h,(),False) for h in C(O,5)]
    assert len(cases)==40
    for V,broken,full in cases:
        W=shapes(broken,acceptance(V))
        for base in Cartesian(range(4),repeat=len(broken)+1):
            t=sum(base)+len(broken)+int(full)
            if t<2:continue
            stats[len(V),'boxes']+=1
            for beta in Cartesian(*[range(3) if u==3 else range(1) for u in base]):
                q=sum(beta)
                if q>2:continue
                bound=(18 if t==2 else 4*t*t+4*t-8) - (0 if full else 2 if t==2 else 4)
                target=[bound,8*t+8,8][q]
                value=sum(w*prod(factor(k,z,u,j) for (k,z),u,j in zip(sig,base,beta)) for sig,w in W.items())
                assert value<=target and (not full or value==target),(V,broken,base,beta,value,target)
                maximum=max(maximum,target-value);minimum=min(minimum,target-value)
                stats[len(V),'coeff']+=1
    print('independent Vandermonde proof',stats)
    print('minimum',minimum,'maximum',maximum)
    assert sum(stats[i,'coeff'] for i in (5,6,7))==1225
    assert sum(stats[i,'boxes'] for i in (5,6,7))==511


if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    verify()
