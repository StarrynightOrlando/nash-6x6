"""Reconstruct signed facets by Boolean inversion, with exact rank examples.
Only integer arithmetic. Uses the two fixed tables and their proved sign rule.
"""
from math import comb,gcd
from itertools import combinations
from collections import Counter
from pathlib import Path
import sys
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(R/'certificates'))
import strong
def bits(a):
    while a:
        yield a&-a
        a&=a-1
def cells(v,j):return (sum(x)for x in combinations(bits(v),j))
def subsets(v):
    yield 0
    t=v
    while t:
        yield t
        t=(t-1)&v
def signed(m):
    Z={};minor={};discrepancy=Counter()
    for f in combinations(range(m),5):
        val={strong.minor(6,f+(j,))for j in range(m)if j not in f}
        if len(val)!=1:continue
        h=val.pop()
        signs=[h*(-1)**j*strong.minor(4,f[:j]+f[j+1:])for j in range(5)]
        x=sum(1<<i for i in f)
        e=1 if sum(signs)>0 else -1
        Z[x]=e
        opposite=[x^(1<<i)for j,i in enumerate(f)if signs[j]!=e]
        if opposite:minor[x]=opposite
        for t in opposite:discrepancy[t]+=2*e
    return Z,minor,discrepancy
def moments(U,delta):
    values={t:delta[t] for t in cells(U,4)}
    for k in (3,2,1,0):
        for t in cells(U,k):
            a=sum(values[t|u]for u in bits(U^t))
            z,r=divmod(a,5-k)
            assert r==0
            values[t]=z
    return values
def test(W,Z,bad,delta):
    ext={F:s for F,s in Z.items() if F&~W}
    H={F:s for F,s in Z.items() if not F&~W}
    adjusted=delta.copy()
    for f,s in ext.items():
        for t in cells(f&W,4):adjusted[t]-=s
    values=moments(W,adjusted)
    assert values[0]==sum(H.values())
    q=len(H)
    assert all(values[t]==sum(s for f,s in H.items()if f&t==t)for t in values)
    return H,values
def exact_rank(A):
    # Integer row operations with a nonzero rational multiplier.
    base={}
    for row in A:
        a=list(row)
        for j,x in enumerate(a):
            if not x:continue
            if j not in base:
                base[j]=a
                break
            b=base[j];p=b[j]
            a[j:]=[p*u-x*v for u,v in zip(a[j:],b[j:])]
            g=gcd(*a[j:])
            if g>1:a[j:]=[u//g for u in a[j:]]
    return len(base)
def square_identities(V,z,bad,mu):
    """Independently enumerate every subset sum and all equal-sign ridges."""
    m=V.bit_count()
    f=len(z)
    lookup=[0]*(V+1)
    for F,s in z.items():lookup[F]=s
    for x in bits(V):
        for a in range(0,V+1,2*x):
            for i in range(a,a+x):lookup[i+x]+=lookup[i]
    B=[sum(mu[t]**2 for t in cells(V,j))for j in range(5)]+[f]
    for r in range(5,m+1):
        rhs=sum(comb(m-10,m-r-j)*s for j,s in enumerate(B) if 0<=m-r-j<=m-10)
        assert sum(lookup[t]**2 for t in cells(V,r))==rhs
    for F in cells(V,5):
        assert sum(lookup[F|u] for u in bits(V^F))==(m-10)*z.get(F,0)+sum(mu[F^i] for i in bits(F))
    upper={}
    for F in z:
        for R in cells(F,4):upper.setdefault(R,[]).append(F)
    assert all(len(v)==2 for v in upper.values())
    same=[X|Y for R,(X,Y)in upper.items()if z[X]==z[Y]]
    assert 4*len(same)==B[4]
    for i in bits(V):
        fi=sum(bool(F&i) for F in z)
        ki=sum(bool(q&i)for q in same)
        assert sum(lookup[W|i]**2 for W in cells(V^i,5))==f+(m-12)*fi+4*ki
    t3=sum(h==3 for h in Counter(t for F in z for t in cells(F,3)).values())
    e4=sum(h==4 for h in Counter(e for F in z for e in cells(F,2)).values())
    floor=sum(lookup[W]**2//4 for W in cells(V,6))
    assert t3-2*e4+floor==len(same)<=sum(map(len,bad.values()))
    print('all subset square sums','m',m,'same-sign ridges',len(same),'t3',t3,
          'e4',e4,'floor sum',floor,flush=True)
def stats(m):
    V=(1<<m)-1
    z,bad,d=signed(m)
    n=m-5
    assert len(z)==(n+1)*(n+2) and len(z)-len(bad)==n*n+2*n-8
    E=list(cells(V,2))
    H,mu=test(V,z,bad,d)
    square_identities(V,z,bad,mu)
    A=[[int(f&e==e)for f in z]for e in E]
    B=[[mu[x|y]for y in E]for x in E]
    r=exact_rank(A);s=exact_rank(B)
    assert 2*r<=len(z)+s
    print('labels',m,'facets',len(z),'omissions',len(bad),'incidence rank',r,'signed moment rank',s,'slack',len(z)+s-2*r,flush=True)
    if m==13:
        # For every possible choice of four complete stars, recover
        # the other 126 variables and check each against the true table.
        trials=0
        for W in cells(V,9):
            adjusted=d.copy();inside={}
            for f,t in z.items():
                if not f&~W:inside[f]=t
                elif (f&W).bit_count()==4:adjusted[f&W]-=t
            local=moments(W,adjusted)
            for f in cells(W,5):
                v=sum((-1)**k.bit_count()*local[k]for k in subsets(W^f))
                assert v==inside.get(f,0)
                trials+=1
        assert trials==comb(13,4)*comb(9,5)
        print('full four-star reconstructions',comb(13,4),'tested values',trials)
        for k in (10,11,12,13):
            W=(1<<k)-1
            H,Q=test(W,z,bad,d)
            count=0
            for c in cells(W,5 if k<=11 else 6):
                lhs=sum(s for f,s in H.items()if not (f&~c) or not(f&c))
                rhs=sum((-1)**t.bit_count()*Q[t] for t in subsets(c) if t.bit_count()<=4)
                assert lhs==rhs
                count+=1
            print('labels left',k,'complementary checks',count)
if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    for m in (11,13,15,17):stats(m)
