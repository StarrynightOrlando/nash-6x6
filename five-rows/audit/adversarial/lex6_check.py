"""Independent small lex lift tests. Build the six-dimensional facets
from seven-point signs, not from either the layer or circular group code."""
from itertools import combinations as choose
from collections import defaultdict, Counter
from functools import lru_cache
import random

def mask(t):return sum(1<<(i-1) for i in t)
def decode(x):return tuple(j+1 for j in range(x.bit_length()) if x>>j&1)
def bits(x):
    while x:yield x&-x;x&=x-1
@lru_cache(None)
def tables(M):
    labels=range(1,M+3);full=(1<<(M+2))-1
    five=[(mask(t),tuple(choose(t,2))) for t in choose(range(1,M+1),5)]
    seven={mask(t):mask(t[:5]) for t in choose(labels,7)}
    six=[]
    for f in choose(labels,6):
        w=mask(f);s=[]
        for a in bits(full^w):
            s.append((seven[w|a],(w>>(a.bit_length())).bit_count()&1))
        six.append((w,tuple(s)))
    return full,five,six
def identify(c):
    M=len(c);full,F,X=tables(M)
    p={v:i for i,v in enumerate(c)}
    orient={u:sum(p[x]>p[y] for x,y in pairs)&1 for u,pairs in F}
    K=[]
    for v,row in X:
        a,b=row[0]
        d=orient[a]^b
        for a,b in row[1:]:
            if orient[a]^b!=d:break
        else:K.append(v)
    return K
def inspect(c):
    M=len(c);m=M+2;n=M-4;full=(1<<m)-1
    K=identify(c);assert len(K)==m*(n+1)*(n+2)//6
    groups=Counter(f|a for f in K for a in bits(full^f))
    Q=sum(max(0,z-2) for z in groups.values())
    trans=[]
    for f in K:
        layers=[groups[f|a]-1 for a in bits(full^f)]
        assert sum(layers)==6
        if layers.count(2)==3:trans.append(f)
    @lru_cache(None)
    def alpha(T):
        if not T:return 0
        z=min(T)
        keep=frozenset(v for v in T if (z&v).bit_count()<5)
        return max(1+alpha(keep),alpha(T-{z}))
    A=alpha(frozenset(trans))
    s=sum(x>6 and x>c[j-1] and x>c[(j+1)%M] for j,x in enumerate(c))
    eta=max(0,(s-1)*(s-4)//2)
    rho=0
    ell={}
    I=Counter();delta=Counter()
    for j in range(6,M+1):
        H=tuple(x for x in c if x<=j)
        p=H.index(j);H=H[p:]+H[:p]
        ell[j]=min(H.index(j-1),j-H.index(j-1))
        if j>=13 and ell[j]>=3:rho+=j-12
        if j==M:continue
        pos={x:t for t,x in enumerate(c)}
        def death(x,y):
            i=(pos[x]+1)%M;d=10**6
            while c[i]!=y:
                d=min(d,c[i]);i=(i+1)%M
            return d
        ages=[death(x,y) for x,y in zip(H,H[1:]+H[:1])]
        for h in range(3,j-3):
            I[j]+=ages[h]<min(ages[0],ages[-1]) or ages[0]==ages[-1]
        for t in (ages,ages[::-1]):
            z=[min(t[0],t[2]),min(t[-1],t[2]),min(t[-1],t[1])]
            delta[j]+=len(set(z))==3
        if j==6:
            a,b,e,d=ages[1:5]
            delta[5]=int(len({min(a,e),min(a,d),min(b,d)})==3)
    D=sum((j-7)*(ell[j]>=3) for j in range(7,M+1))
    assert Q-m*n==D+sum(I.values())-sum(delta.values()),(c,Q,D,I,delta)
    assert Q>=m*n and Q-A>=m*n-3+rho+eta,(c,Q,A,rho,eta)
    layers=defaultdict(list)
    for x in trans:
        f=decode(x);j,v=f[-2:]
        key='terminal' if j==M+1 else ('B' if v==m else 'A')+str(j)
        layers[key].append(f)
    for j in range(8,M+1):
        h=alpha(frozenset(map(mask,layers['B'+str(j)])))
        assert h<=(0 if ell[j]==1 else 1 if ell[j] in (2,3) else 2),(c,j,ell[j],h,layers)
    for j in range(7,M+1):
        H=tuple(x for x in c if x<=j)
        p0=H.index(j);H=H[p0:]+H[:p0]
        if j>=8:
            if (H[2],H[-1])==(j-1,j-2) or (H[-2],H[1])==(j-1,j-2):
                assert not layers['B'+str(j)]
        if j>=9 and ell[j]<=2:
            assert not layers['A'+str(j)]
        if j>=10 and ell[j]==3:
            assert not layers['A'+str(j)]
    assert alpha(frozenset(map(mask,layers['A7']+layers['A8'])))<=1+(ell[8]>=3)
    assert len(layers['terminal'])<=(1 if ell[M]<=2 else 2)
    assert all(M not in f for f in layers['terminal'])
    if M==10 and ell[M]==4:assert not layers['terminal']
    peaks={x for j,x in enumerate(c) if x>6 and x>c[j-1] and x>c[(j+1)%M]}
    slack={j:sum(v>j for v in peaks)-1-delta[j] for j in range(6,M)}
    assert min(slack.values())>=0 and slack[6]>=delta[5]
    assert sum(slack.values())-delta[5]>=(s-1)*(s-2)//2
    return Q,A,ell,layers
def family(M):
    if M==6:yield tuple(range(1,7));return
    for v in family(M-1):
        for j in range(1,len(v)+1):yield v[:j]+(M,)+v[j:]
def controls():
    r=random.Random(31081);total=0;bad1=bad2=None
    for c in family(10):
        if total>0 and r.random()>.055:continue
        Q,A,ell,F=inspect(c);total+=1
        if F['B7'] and ell[7]==1 and not bad1:bad1=(c,F['B7'])
        h=tuple(x for x in c if x<=7);p=h.index(7);h=h[p:]+h[:p]
        if F['B7'] and ((h[2]==6 and h[-1]==5) or (h[-2]==6 and h[1]==5)) and not bad2:bad2=(c,F['B7'])
    for M in (10,12,14):
        cases=[tuple(range(1,M+1)),tuple(range(1,M+1,2))+tuple(range(2,M+1,2))]
        cases.extend(tuple(r.sample(range(1,M+1),M)) for _ in range(8))
        summary=[]
        for c in cases:
            Q,A,ell,F=inspect(c);summary.append((Q,A));total+=1
        print('M',M,'Q,alpha',summary)
    for c in ((1,8,9,2,10,3,4,5,7,6),(7,1,6,2,8,9,10,3,4,5)):
        q,A,ell,L=inspect(c);total+=1
        assert L['B7']
        print('B7 caveat',c,'ell[7]',ell[7],'triple overlaps',L['B7'])
    print('all sampled orders',total)
if __name__=='__main__':
    if not __debug__:raise SystemExit('Run with assertions enabled')
    controls()
