"""Integer checks for the exact dimension-drop recurrence of paired flags.
No imports from exploratory search code. With --family, read the two coefficient
arrays in ../../certificates/blocks.py by literal extraction only.
"""
from collections import Counter
from itertools import combinations as choose, product
from functools import lru_cache
from math import comb
from random import Random
from pathlib import Path
import ast,sys


def pm(i):
    return -1 if i%2 else 1


def A(r,t):
    """Words made from empty, full, and right-then-left tokens."""
    if r<0 or t<r:return 0
    return sum(comb(r,j)*comb(t-j,r) for j in range(min(r,t-r)+1))


def count(k,e,g,t):
    if k<0 or t<0:return 0
    if e==g==1:return int(k==0)
    if e==g==-1:return int(k==2*t)
    if k%2:return A(k//2,t-1)
    if e==1:return A(k//2,t)
    if not k:return int(t==0)
    return A(k//2-1,t-2)


def brute(k,e,g,t):
    found=0
    for J in choose(range(2*t),k):
        if any(pm(sum(i<j for i in J))!=e for j in range(2*t) if j not in J):continue
        if any(pm(i+j)!=g for i,j in enumerate(sorted(J,key=lambda z:z^1))):continue
        found+=1
    return found


def check_tokens():
    for t in range(7):
        for k,e,g in product(range(2*t+3),(1,-1),(1,-1)):
            assert count(k,e,g,t)==brute(k,e,g,t)
    for t in range(2,31):
        for k,e,g in product(range(2,2*t+4),(1,-1),(1,-1)):
            delta=count(k,e,g,t)-count(k,e,g,t-1)
            raw=count(k-2,e,g,t-1)+count(k-2,e,g,t-2)
            correction=2*int(k==2 and e==g==1)+2*int(k==2*t-2 and e==g==-1)
            assert raw-delta==correction,(k,e,g,t)
    print('block test passed: all subsets t=0..6, recurrence t=2..30')


def det(rows):
    if not rows:return 1
    a=[list(r) for r in rows];sign=prev=1
    for j in range(len(a)-1):
        k=next((k for k in range(j,len(a)) if a[k][j]),None)
        if k is None:return 0
        if k!=j:
            a[j],a[k]=a[k],a[j];sign=-sign
        for i in range(j+1,len(a)):
            for h in range(j+1,len(a)):
                v,r=divmod(a[j][j]*a[i][h]-a[i][j]*a[j][h],prev)
                assert not r
                a[i][h]=v
        prev=a[j][j]
    return sign*a[-1][-1]


def sgn(D):
    if not D:raise ValueError('nongeneric')
    return 1 if D>0 else -1


def flags(rows,arc=None):
    c=len(rows);d=len(rows[0])
    def minor(q):
        if arc is None:return sgn(det([rows[i][:len(q)] for i in q]))
        return sgn(det([rows[i] for i in q]+list(arc[:d-len(q)])))
    zero=minor(())
    return {f:minor(f)*zero for a in range(d+1) for f in choose(range(c),a)}


def histogram(c,d,X,Y):
    H=Counter()
    for a in range(d+1):
        for F in choose(range(c),a):
            r={pm(sum(i>j for i in F))*X[tuple(sorted(F+(j,)))]*X[F] for j in range(c) if j not in F}
            if len(r)>1:continue
            # If c=d and all old labels are taken, no old external test remains.
            e=r.pop() if r else 1
            q={pm(i)*Y[F[:i]+F[i+1:]] for i in range(a)}
            if len(q)>1:continue
            if a==0:
                H[a,e,-1]+=1;H[a,e,1]+=1
            elif a==d:
                H[a,e,1]+=1  # k=0 does not test g
            else:
                H[a,e,pm(a)*q.pop()*Y[F]]+=1
    return H


def total(H,d,t):
    return sum(v*count(d-a,e,g,t) for (a,e,g),v in H.items())


def expand(K,G,t):
    # Direct integer expansion of the normalized arc at small positive values.
    c=len(K);d=len(K[0])-1;V=range(c+2*t)
    scale=10**30
    def arc(x,degree):
        return [pm(j)*x**j*scale**(degree-j) for j in range(degree,-1,-1)]
    KH=K+[arc(i+1,d) for i in range(2*t)]
    GH=G+[[pm(i)*v for v in arc((i^1)+1,d-2)] for i in range(2*t)]
    @lru_cache(None)
    def g(D):return sgn(det([GH[j] for j in D]))
    @lru_cache(None)
    def k(D):return sgn(det([KH[j] for j in D]))
    return sum(len({pm(i)*g(F[:i]+F[i+1:]) for i in range(d)})==1 and
               len({pm(sum(i>j for i in F))*k(tuple(sorted(F+(j,)))) for j in V if j not in F})==1
               for F in choose(V,d))


def investigate(c,d,X,Y,example=None):
    H=histogram(c,d,X,Y);L=histogram(c,d-2,X,Y)
    for t in range(2,16):
        diff=total(H,d,t)-total(H,d,t-1)
        p=total(L,d-2,t-1)+total(L,d-2,t-2)
        assert p-diff==2*(H[d-2,1,1]+H[d-2*t+2,-1,-1]),(c,d,t,p,diff)
    if example is not None:
        K,G=example
        for t in (1,2):
            assert total(H,d,t)==expand(K,G,t)
            assert total(L,d-2,t)==expand([x[:-2] for x in K],[x[:-2] for x in G],t)
    return H,L


def checks():
    rng=Random(1704863)
    for d in (4,5,6):
        c=d+2
        for test in (0,1,2):
            while True:
                K=[[rng.randint(-2000,2000) for _ in range(d)]+[rng.randint(1,2000)] for i in range(c)]
                G=[[rng.randint(-2000,2000) for _ in range(d-1)] for i in range(c)]
                if test:K=[[pm(test)*abs(p[0])]+p[1:] for p in K]
                try:X=flags(K);Y=flags(G)
                except ValueError:continue
                break
            investigate(c,d,X,Y,(K,G) if test==0 and d<=6 else None)
    print('generic integer flags: d=4..6 passed, direct expansions d=4..6')
    for c in (6,8,10,12,14):
        K=[[i**j for j in range(7)] for i in range(c)]
        G=[[pm(i)*(i^1)**j for j in range(5)] for i in range(c)]
        H,L=investigate(c,6,flags(K),flags(G),(K,G) if c<=8 else None)
        for t in range(1,16):
            m=c+2*t
            assert total(H,6,t)==m*((m-6)**2+2)//6
            assert total(L,4,t)==m*(m-4)//2
        print('cyclic old count',c,'N6',[total(H,6,t) for t in range(1,5)])


def family(path):
    tree=ast.parse(path.read_text(encoding='utf-8-sig'))
    rows={s.targets[0].id:ast.literal_eval(s.value) for s in tree.body
          if isinstance(s,ast.Assign) and isinstance(s.targets[0],ast.Name) and s.targets[0].id in ('K','G')}
    c=11;d=5
    k,g=rows['K'],rows['G']
    H,L=investigate(c,d,flags(k[:c],k[c:]),flags(g[:c],g[c:]))
    expected={(1,1,-1):2,(2,-1,1):2,(2,1,-1):2,(3,-1,1):2,(3,1,-1):14,
              (4,-1,1):10,(4,1,-1):12,(5,-1,1):8,(5,1,1):32}
    assert dict(H)==expected
    assert min(row[-1] for row in k[:12])>0
    print('family core histogram',sorted(H.items()))
    print('family projection histogram',sorted(L.items()))
    print('t  N5   N3   N5 increment   ++ term   -- term')
    for t in range(10):
        y=total(H,d,t);assert y==(6+2*t)**2+4
        z=total(L,3,t);assert z==16+4*t
        if t<2:print(t,y,z)
        else: print(t,y,z,y-total(H,d,t-1),2*H[3,1,1],2*H[7-2*t,-1,-1])


if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    check_tokens()
    checks()
    if '--family' in sys.argv:
        family(Path(__file__).resolve().parents[2]/'certificates'/'blocks.py')
