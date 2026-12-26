"""Small checks for the article. No classification or LP input."""
from collections import Counter,defaultdict
from fractions import Fraction as R
from functools import lru_cache
from itertools import combinations as C
from random import Random

def bits(m):
    while m:
        yield m&-m
        m&=m-1
def special(H,V):
    incidence=defaultdict(list)
    for f in H:
        for i in bits(V^f):incidence[i|f].append(i)
    tri=[(w,w^sum(z))for w,z in incidence.items() if len(z)==3]
    assert len(tri)>=V.bit_count()
    result=defaultdict(list)
    for f in H:
        cand=[]
        for i in bits(V^f):
            z=incidence[f|i]
            if len(z)==2:cand.append((i,sum(z)^i))
        if len(cand)==2:
            (v,a),(y,b)=cand
            result[v].append(y|a|b)
            result[y].append(v|a|b)
    return tri,result
def tests(M,seed=192):
    rng=Random(seed+M)
    V=(1<<M)-1
    ring=list(range(M-2));rng.shuffle(ring)
    # First make a possibly noncyclic four-dimensional neighborly example.
    hsign={sum(w):(-1)**sum(ring.index(a.bit_length()-1)>ring.index(b.bit_length()-1)
           for a,b in C(w[:3],2)) for w in C(bits(V),5)}
    @lru_cache(None)
    def H(Y):
        out=set()
        for u in C(bits(Y),4):
            f=sum(u)
            if len({hsign[f|x]*(-1)**(f&(x-1)).bit_count()for x in bits(Y^f)})==1:
                out.add(f)
        assert len(out)==Y.bit_count()*(Y.bit_count()-3)//2
        return out
    def coeff(Y,hidden):
        j=Y.bit_count()
        f=H(Y);tri,adj=special(f,Y)
        r=Counter(a for _,u in tri for a in bits(u))
        s=Counter(a for w,u in tri for a in bits(w^u))
        X=Counter()
        for x in hidden:
            for y in f-hidden:
                if (x^y).bit_count()==2:
                    for z in bits(x^y):X[z]+=1
        D={x:R(3*r[x]+4*s[x],2)for x in bits(Y)}
        assert sum(D.values())==9*len(tri)
        assert sum(X.values()) in (0,4*j-8)
        assert sum(3*len(adj[x]) for x in bits(Y))<=3*j*(j-3)
        return len(tri),D,X,adj
    def cost(order):
        F=set();d=0;z=0;Y=0
        low=3
        for j,x in enumerate(order,1):
            Y|=x
            if j<5:continue
            u=order[j] if j<M else (1<<M)
            m=1<<(M+1)
            for f in H(Y):
                if not x&f:F.add(f|x|u)
            if j>5:
                for f in H(Y^x)-H(Y):F.add(f|x|m)
            else:F.add(Y|m)
            if j<6:continue
            hidden=H(Y)-H(Y|u) if j<M else set()
            t,D,X,adj=coeff(Y,hidden)
            p=sum(bool(w&order[j-2]) for w in adj[x])
            d+=2*j-5+t-D[x]-X[x]-p
            z+=R(3*j,2*t)*D[x]+X[x]+p
            if j>=9:low+=2*j-5+t-D[x]-X[x]-p
        for f in H(V):F.add(f|(1<<M)|(1<<(M+1)))
        full=(1<<(M+2))-1
        assert len(F)==(M+2)*(M-3)*(M-2)//6
        k=Counter(f|x for f in F for x in bits(full^f))
        Q=sum(max(0,v-2)for v in k.values())
        marked=sum(sum(k[f|x]>=3 for x in bits(full^f))==3 for f in F)
        # Replacing alpha by the entire count is an extra check on these samples.
        assert Q-marked>=3+d
        assert Q-marked>=low
        assert Q-marked>=R(3*M*M-3*M-34,2)-2*M-z
        return Q,marked,low
    def greedy():
        Y=V;order=[];last=[]
        for j in range(M,8,-1):
            hidden=H(Y)-H(Y|order[-1])if order else set()
            t,D,X,adj=coeff(Y,hidden)
            def value(x):
                return D[x]+X[x]+R(3*len(adj[x]),j-1)+sum(bool(w&x)for w in last)
            x=min(bits(Y),key=value)
            last=adj[x]
            order.append(x);Y^=x
        x=min(bits(Y),key=lambda a:sum(bool(w&a) for w in last))
        order.append(x);Y^=x
        return list(bits(Y))+order[::-1]
    result=cost(greedy())
    expected=7-R(8,M)+sum(3*j-21+R(8,j)+R(6,j-1)for j in range(9,M+1))
    assert result[-1]>=expected
    print('M',M,'conditional-expectation order Q,all triples,floor proof',result[:2],result[2]//1,'global expected floor',expected//1)
    for _ in range(3):
        q=list(bits(V));rng.shuffle(q);cost(q)
if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    for M in (10,12,14):tests(M)
    print('OK')
