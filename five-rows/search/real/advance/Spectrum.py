"""Open coordinate realizations of one labelled polytope pair with many
different contraction counts. Python 3 standard library.
Default: verify individual small cases. --rows n low0 [low1 ...] emits integers.
"""
from pathlib import Path
from itertools import combinations as choose
from collections import Counter
import json
import sys
import anti
from exchange import Check,bitset,bits
from FlagRecurrence import det


def amplitudes(t,low):
    assert low and set(low)<=set(range(t))
    return [11**(t-min(abs(j-k) for k in low)) for j in range(t)]


def rows(n,amp):
    assert n>=6 and n%2==0 and len(amp)==(n-2)//2 and all(type(x) is int and x>0 for x in amp)
    r=n-2;M=(r+1)**7;R=10**6*M*(r+1)**8*max(amp)
    K,_=anti.strong.rows(n)
    G=list(anti.strong.G)
    for i in (2,3):G[i]=(-1,)+tuple(x*R**4 for x in G[i][1:])
    for s in range(r):
        i=s^1;x=i+1
        z=M*anti.pm(i+1)*amp[i//2]+x**3
        G.append(tuple(anti.pm(s)*v for v in (-z,x*x*R*M,-x*R*R*M,R**3*M)))
    return dict(K=K,G=G,N=n*n+2*n-8)


def high(amp,j):
    # The Lagrange divided-difference correction from x^3/M is positive.
    # It settles exact equality towards positive for all three tests.
    if j==0:return amp[1]>=5*amp[0]
    if j+1==len(amp):return amp[j-1]>5*amp[j]
    return amp[j-1]+amp[j+1]>=10*amp[j]


def witnesses(n,j):
    r=n-2
    new=lambda i:7+i
    P=[new(2*j),new(2*j+1)]
    if not j:F=[3,7,8,9]
    elif 2*j+2==r:F=[2,new(r-3),new(r-2),new(r-1)]
    else:F=[new(i) for i in range(2*j-1,2*j+3)]
    return P,[(v,*F) for v in (0,1)]


def survives(G,P,F):
    signs=set()
    for i,x in enumerate(F):
        if x in P:continue
        val=det([G[y] for y in F if y!=x])
        assert val
        signs.add(((-1)**i)*val>0)
    return len(signs)==1


def universal(ck):
    f=Counter(q for w in ck.Kfac for q in choose(bits(w),2))
    E={q for q,w in f.items() if w==2*ck.n+2}
    expected={(0,5),(1,3),(2,6),(3,4),(3,5),(4,5),(4,6),(5,6),(0,ck.n+4)}
    expected.update((s,s+1) for s in range(7,ck.n+4))
    assert E==expected
    d=Counter(i for q in E for i in q)
    assert [i for i in d if d[i]==4]==[5]
    assert [i for i in d if d[i]==2 and tuple(sorted((i,5))) in E]==[0]
    return len(E)


def small(n):
    t=(n-2)//2;base=Check(anti.rows(n))
    subsets=0;direct=0
    assert universal(base)==n+6
    for m in range(1,1<<t):
        low=set(bits(m))
        amp=amplitudes(t,low)
        obj=rows(n,amp)
        g=obj['G']
        assert all(high(amp,j)==(j not in low) for j in range(t))
        for j in range(t):
            P,E=witnesses(n,j)
            for F in E:
                f=bitset(F)
                assert f in base.Kfac and f not in base.S
                assert survives(g,P,F)==(j not in low)
            assert sum(1 for f in base.S if bitset(P)&f==bitset(P))==2*n
        subsets+=1
        if n<=8 or m in (1,(1<<t)-1):
            a=Check(obj)
            assert a.Kfac==base.Kfac and a.Gpos==base.Gpos and a.S==base.S
            assert a.k==base.k
            vals=[len(a.g[3<<(7+2*j)]) for j in range(t)]
            assert vals==[2*n+(0 if j in low else 2) for j in range(t)]
            assert set(p for p,r in a.g.items() if len(r)==2*n+2)=={3<<(7+2*j) for j in range(t) if j not in low}
            direct+=1
    print('n',n,'distinct spectra checked',subsets,'all table entries directly compared for',direct,flush=True)
    # Descending amplitudes. Direct check along every step of the chain.
    data=rows(n,[11**(t-j) for j in range(t)])
    for cut in range(t-1):
        obj={k:list(data[k][:7])+list(data[k][7+2*cut:]) for k in ('K','G')}
        q=Check(obj,validate=False);k=n-2*cut
        assert q.N==k*k+2*k-8
        C=3<<(k+3);D=3<<7
        tri=(len(q.k[D]),len(q.g[C]),len(q.CD(C,D)))
        assert tri==(18 if k==6 else k*k-2*k-8,2*k+2,8 if k==6 else 2*k-2)
        assert sum(tri)==q.N
        print(' chain',k,q.N,tri)


if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    if '--rows' in sys.argv:
        j=sys.argv.index('--rows');n=int(sys.argv[j+1]);t=(n-2)//2
        print(json.dumps(rows(n,amplitudes(t,set(map(int,sys.argv[j+2:]))))))
    else:
        for n in (6,8,10,12):small(n)
        for amp in ((1,5,1),(5,1,5)):
            g=rows(8,amp)['G']
            for j in range(3):
                P,E=witnesses(8,j)
                assert all(survives(g,P,F)==high(amp,j) for F in E)
            print('Equality thresholds checked',amp,[high(amp,j) for j in range(3)])
