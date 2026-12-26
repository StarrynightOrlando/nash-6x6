"""Check the local counting table used in the article, standard library only."""
from itertools import combinations as choose
from collections import Counter
import argparse

def bits(m):
    while m:
        yield m&-m
        m&=m-1
def check(m,chosen):
    full=2**m-1
    def Q(i,*p):return sum(1<<((i+j)%m)for j in p)
    E=[Q(i,0,1)for i in range(m)]
    old={x|y|z for x,y,z in choose(E,3)if (x|y|z).bit_count()==6}
    F=old.copy()
    for i in chosen:
        w=Q(i,*range(7))
        r={w^Q(i,j)for j in (0,2,4,6)}
        t={w^Q(i,j)for j in (1,3,5)}
        assert r<=F and not t&F
        F=(F-r)|t
    assert len(F)==m*(m-5)*(m-4)//6-len(chosen)
    k=Counter(f|j for f in F for j in bits(full^f))
    assert max(k.values())==4
    D=sum(max(v-2,0)for v in k.values())
    assert D==m*(m-6)-len(chosen)
    hit={f:{f|i for i in bits(full^f)if k[f|i]>=3}for f in F}
    X={f for f in F if len(hit[f])>=3}
    Y=set()
    for i in chosen:
        W=Q(i,*range(7))
        M=W^Q(i,3)
        Y.add(M)
        assert hit[M]=={W,M|Q(i,-1),M|Q(i,7)}
        for rev in (0,1):
            def P(*v):return Q(i,*(6-j if rev else j for j in v))
            prev=(i+(2 if rev else -2))%m
            L=P(-1,0,1,2,4,5)
            if prev not in chosen:
                Y.add(L)
            A=P(-1,0,1,2,3,4,5)
            T=P(-1,0,2,3,4,5,6)
            assert k[T]==4
            assert hit[P(0,2,3,4,5,6)]=={T,W}
            assert hit[P(-1,0,2,3,5,6)]=={T}
            partners=hit[P(-1,0,2,3,4,5)]-{T}
            if prev in chosen:
                assert partners=={P(-2,-1,0,2,3,4,5)}
                assert k[A]==2
            else:
                assert partners=={A} and A in hit[L]
    assert X==Y
    return len(X)
def run(full):
    for m in ((12,14) if full else (12,)):
        H=Counter()
        for mask in range(1<<m):
            if mask&((mask<<1)|(mask>>(m-1))):continue
            R={j for j in range(m)if mask>>j&1}
            H[check(m,R)]+=1
        print('m',m,'admissible starting sets',sum(H.values()),'histogram',sorted(H.items()))
    for m in (16,18,24,32):
        for R in ({0,2,4,6},set(range(0,m,2)),{0,3,6,9}):
            check(m,R)
        print('m',m,'three samples passed')
def realize(m,chosen):
    """Integer last coordinates at 0,...,m-1. No occupied wrap-around windows."""
    from math import comb
    assert min(chosen,default=0)>=0 and max(chosen,default=0)<=m-7
    f=[0]*6
    for j in range(m-6):
        w=-1 if j in chosen else m**m
        f.append(w-sum((-1)**i*comb(6,i)*f[j+i]for i in range(6)))
    return f

def check_realization(m,chosen):
    from math import prod
    f=realize(m,chosen)
    h={}
    for t in choose(range(m),7):
        x=sum((-1)**j*f[y]*prod(b-a for a,b in choose(t[:j]+t[j+1:],2))for j,y in enumerate(t))
        assert x
        assert (x<0)==(t[-1]-t[0]==6 and t[0]in chosen)
        h[sum(1<<j for j in t)]=1 if x>0 else -1
    V=(1<<m)-1
    K={sum(t) for t in choose(bits(V),6)if len({(-1)**(sum(t)&(a-1)).bit_count()*h[sum(t)|a]for a in bits(V^sum(t))})==1}
    edges=[(1<<j)|(1<<((j+1)%m))for j in range(m)]
    B={i|j|k for i,j,k in choose(edges,3)if (i|j|k).bit_count()==6}
    for i in chosen:
        W=((1<<7)-1)<<i
        B^={W^a for a in bits(W)}
    assert K==B

if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    ap=argparse.ArgumentParser()
    ap.add_argument('--full',action='store_true')
    run(ap.parse_args().full)

    for m,I in [(12,{0,2,5}),(14,{0,2,4,6}),(16,{0,3,5,8})]:
        check_realization(m,I)
        print('integer realization',m,sorted(I),'verified')
