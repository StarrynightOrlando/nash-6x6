"""Integer sanity checks of the general restoration identities. No maximization claim."""
from itertools import combinations as choose
from collections import Counter
from functools import lru_cache
from random import Random

def bits(m):
    while m:
        yield m&-m
        m&=m-1

def mask(items):return sum(1<<j for j in items)

def affine_tables(points):
    @lru_cache(None)
    def det(q):
        if not q:return 1
        return sum((-1)**(len(q)-i-1)*points[x][len(q)-1]*det(q[:i]+q[i+1:]) for i,x in enumerate(q))
    out={mask(q):det(q) for q in choose(range(len(points)),7)}
    assert all(out.values())
    return {f:(1 if v>0 else -1)for f,v in out.items()}

def analyze(points):
    m=len(points);v=(1<<m)-1;n=m-6
    D=affine_tables(points)
    F=set();patch={i:set()for i in bits(v)}
    for f in map(sum,choose(bits(v),6)):
        p={j for j in bits(v^f)if D[f|j]*(-1)**(f&(j-1)).bit_count()>0}
        if len(p) in (0,n):F.add(f)
        elif len(p)==1:patch[next(iter(p))].add(f)
        elif len(p)==n-1:patch[(v^f)^sum(p)].add(f)
    assert all(any(f&i for f in F)for i in bits(v))
    k=Counter(f|j for f in F for j in bits(v^f))
    b=Counter(f|j for j,G in patch.items()for f in G)
    assert all(sum(b[f|j]for j in bits(v^f))==6 for f in F)
    assert all(k[w]+b[w]<=7 for w in D)
    R={};B=sum(b.values())
    for r in [2,3,4]:
        holes={T for T in map(sum,choose(bits(v),r)) if not any(T&f==T for f in F)}
        R[r]={T:sum(any(T&f==T for f in patch[j]) for j in bits(v^T))for T in holes}
        assert all(x<=7-r for x in R[r].values())
        minimal={T for T in holes if all(any((T^a)&f==T^a for f in F)for a in bits(T))}
        assert sum(R[r][T]==7-r for T in minimal)==sum(k[w]==r and b[w]==7-r for w in D)
    q,t=len(R[2]),len(R[3]);R2,R3=sum(R[2].values()),sum(R[3].values())
    assert len(F)==m*(n+1)*(n+2)//6-t+2*q
    assert B==m*n*(n+1)//2-3*t+R3+8*q-2*R2
    loss=sum(b[w]*max(0,2-k[w])for w in D)
    light=sum(max(k[w]-2,0)*max(2-b[w],0)for w in D)
    heavy=sum(max(k[w]-2,0)*max(b[w]-2,0)for w in D)
    Q=sum(max(0,a-2)for a in k.values())
    assert 2*Q==2*m*(n+1)-2*R3-4*q+4*R2+loss+light-heavy
    groups=Counter((k[w],b[w])for w in D)
    g=sum(r==3 and not any(e&T==e for e in R[2])for T,r in R[3].items())
    assert groups[3,3]<=2*g+4*groups[3,4]
    assert 3*(4*t-R3+2*R2)>=(m+18)*q
    assert sum(r==4 and any(e&T==e for e in R[2])for T,r in R[3].items())<=sum({4:2,5:10}.get(r,0) for r in R[2].values())
    print('m',m,'q,t',q,t,'R2,R3',R2,R3,'B',B,'Q',Q,'D,A,H',loss,light,heavy)

if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    rng=Random(9263517)
    for m in (12,14):
        for d in (6,5,4,3,2):
            p=[[i**k for k in range(d+1)]+[rng.randint(-10**6,10**6)for k in range(6-d)]for i in range(1,m+1)]
            analyze(p)
    print('OK')

