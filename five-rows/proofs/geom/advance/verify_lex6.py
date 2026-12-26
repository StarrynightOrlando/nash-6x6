"""Small exact checks for the article. Only integers and the Python standard library.
The checks are illustrative; the general proof does not depend on them.
"""
from functools import lru_cache
from collections import Counter
from itertools import combinations as choose
import argparse

def subsets(N):
    while N:
        b=N&-N
        yield b
        N-=b

def ring(order,j):
    t=[i for i in order if i<=j]
    k=t.index(j)
    return t[k:]+t[:k]

def h4(order,j):
    x=ring(order,j)
    p=[(1<<a)|(1<<b)for a,b in zip(x,x[1:]+x[:1])]
    return {f|g for f,g in choose(p,2) if not f&g}

def layers(order):
    M=len(order)
    m=M+2
    table={}
    for j in range(5,M+1):
        H=h4(order,j)
        new=(1<<j)|(1<<(j+1))
        z=(1<<j)|(1<<m)
        if j==5:hidden={sum(1<<u for u in range(1,5))}
        else:hidden=h4(order,j-1)-H
        table[j,'A']={f|new for f in H if f>>j&1==0}
        table[j,'B']={f|z for f in hidden}
    table[M+1,'C']={f|(1<<m)|(1<<(m-1))for f in h4(order,M)}
    return table

def chirotope_facets(order):
    m=len(order)+2
    signs={}
    for W in choose(range(1,m+1),7):
        z=[order.index(v) for v in W[:5]]
        signs[sum(1<<v for v in W)]=(-1)**sum(a>b for a,b in choose(z,2))
    ans=set()
    for F in choose(range(1,m+1),6):
        f=sum(1<<u for u in F)
        if len({signs[f|a]*(-1)**(f&(a-1)).bit_count() for a in subsets((2**(m+1)-2)^f)})==1:
            ans.add(f)
    return ans

def alpha(X):
    z=list(X)
    edge=[sum(1<<j for j,y in enumerate(z) if (x^y).bit_count()==2) for x in z]
    @lru_cache(None)
    def maximum(r):
        if not r:return 0
        b=r&-r
        return max(maximum(r^b),1+maximum((r^b)&~edge[b.bit_length()-1]))
    return maximum((1<<len(z))-1)

def gaps(order,j):
    a=order.index(j)
    z=order[a:]+order[:a]
    q=[]
    h=len(order)+1
    for t in z[1:]+[j]:
        if t<=j:
            q.append(h)
            h=len(order)+1
        else:h=min(h,t)
    return q

def evaluate(order,direct=False):
    M=len(order);m=M+2;n=m-6
    L=layers(order)
    F=set().union(*L.values())
    if direct:assert F==chirotope_facets(order)
    V=2**(m+1)-2
    assert len(F)==m*(n+1)*(n+2)//6
    cnt=Counter(f|x for f in F for x in subsets(V^f))
    assert max(cnt.values())==4
    Q=sum(max(0,k-2) for k in cnt.values())
    X={f for f in F if sum(cnt[f|x]>=3 for x in subsets(V^f))==3}
    a=alpha(X)
    assert Q>=m*n
    assert Q-a>=m*n-3
    x={j:len(H&X)for j,H in L.items()}
    y={j:alpha(H&X)for j,H in L.items()}
    assert not x[5,'A']+x[5,'B']+x[6,'A']+x[6,'B']
    if M<10:return Q,a,len(X)
    A={j:gaps(order,j)for j in range(6,M+1)}
    J={j:min(ring(order,j).index(j-1),j-ring(order,j).index(j-1))for j in A}
    P={j for j in range(7,M+1) if A[j][0]==A[j][-1]==M+1}
    rho=sum((j-12)*(J[j]>=3)for j in range(13,M+1))
    eta=max(0,(len(P)-1)*(len(P)-4)//2)
    assert Q-a>=m*n-3+rho+eta
    d={};I={};s={};E={j:(j-7)*(J[j]>2)for j in range(7,M+1)}
    for j in range(6,M):
        g=A[j]
        d[j]=sum(len({min(t[-1],t[2]),min(t[0],t[2]),min(t[-1],t[1])})==3 for t in (g,g[::-1]))
        I[j]=sum(v<min(g[0],g[-1])or j in P for v in g[3:-3])
        s[j]=sum(k>j for k in P)-1-d[j]
        assert s[j]>=0
        assert y[j,'B']<=I[j]
    h=A[6]
    loss=int(len({min(h[1],h[3]),min(h[1],h[4]),min(h[2],h[4])})==3)
    assert loss<=s[6]
    assert Q-m*n==sum(E.values())+sum(I.values())-sum(d.values())-loss
    assert Q-m*n==sum(E.values())+sum(I[j]for j in I if j not in P)+sum(s.values())-loss
    assert alpha((L[7,'A']|L[8,'A'])&X)<=1+E[8]
    for j in range(7,M+1):
        assert y[j,'B']<=(1 if j<=8 or J[j]<=3 else 2)
        if j>=9:
            assert x[j,'A']<=E[j]
            assert x[j,'A']+y[j,'B']-E[j]<=1
            if j>=11 and J[j]>=3:assert x[j,'A']+y[j,'B']-E[j]<=0
    c=x[M+1,'C']
    assert c<=(1 if J[M]<=2 else 2)
    if J[M]!=2:assert x[M,'A']+y[M,'B']+c-E[M]<=1
    else:assert x[M,'A']+y[M,'B']+c-E[M]<=2
    if len(P) in (2,3) and J[M]==2 and y[M,'B'] and c:
        assert (alpha((L[7,'A']|L[8,'A'])&X)<1+E[8] or
                any(k!=M and (k>=9 and x[k,'A']+y[k,'B']<=E[k] or k<9 and not y[k,'B'])for k in P))
    return Q,a,len(X)

def orders(M):
    if M==6:
        yield list(range(1,7))
        return
    for p in orders(M-1):
        for j in range(M-1):
            yield p[:j]+[M]+p[j:]

def main(full=False):
    for M in (8,10,12,14,16):
        for z in [list(range(1,M+1)),list(range(1,M+1,2))+list(range(2,M+1,2))]:
            print('sample',z,'Q, alpha, triple-overlaps',evaluate(z,True),flush=True)
    for M in ((8,10) if full else (8,)):
        S=Counter();T=Counter()
        for p in orders(M):
            Q,a,_=evaluate(p)
            h=Q-(M+2)*(M-4)
            S[h]+=1;T[h-a]+=1
        print('M',M,'orders',sum(S.values()),'Q surplus',dict(sorted(S.items())),'net',dict(sorted(T.items())),flush=True)
    print('OK')
if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    ap=argparse.ArgumentParser()
    ap.add_argument('--full',action='store_true')
    main(ap.parse_args().full)

