"""Exact certificate. Any even n>=6: a 5-by-n game with n^2+2n-9 real equilibria.
Run py -B strong.py to check the infinite construction and n=6,8,10,12.
Options: --write, --finite-only, --matrices-only, --proof-only, and optional n's.
Only the standard library. The proof does not read any companion files.
"""
from functools import lru_cache
from fractions import Fraction as R
from itertools import combinations as choose
from math import comb, gcd, lcm
from collections import Counter
import json
from pathlib import Path
import argparse

K=(
 (-4,1,-4,3,0,2),
 (1,1,0,2,0,0),
 (1,3,-3,0,0,0),
 (1,4,3,-1,0,-1),
 (-1,4,0,-1,-3,0),
 (-3,3,-2,1,1,0),
 (-1,5,-3,0,-5,0))
G=(
 (4,-1,1,-2),
 (1,1,-2,1),
 (-1,2,4,3),
 (-1,-6,1,-6),
 (2,0,3,1),
 (-2,2,1,-1),
 (-5,-2,1,0))
BASE=512
I=(0,1,2,5,6)
fixed=tuple(range(7))
def pm(i):return (-1)**i

@lru_cache(maxsize=65536)
def det(rows):
    if not rows:return 1
    k=len(rows)-1
    return sum(pm(i+k)*row[-1]*det(tuple(t[:-1] for t in rows[:i]+rows[i+1:]))
               for i,row in enumerate(rows) if row[-1])

@lru_cache(None)
def flag(d,old):
    T=K if d==6 else G
    a=len(old)
    D=det(tuple(T[i][:a] for i in old))
    assert D!=0
    return (D>0)-(D<0)

def all_radii():
    # Coefficients of (-1,T,-T^2,...), in increasing powers of T-BASE.
    for T in (K,G):
        d=len(T[0])
        W=tuple(tuple(pm(j+1)*comb(j,k)*BASE**(j-k) if j>=k else 0
                      for j in range(d)) for k in range(d))
        n=p=0
        for r in range(d+1):
            for old in choose(fixed,d-r):
                f=flag(d,old)
                n+=1
                for coeffs in choose(W,r):
                    val=det(tuple(T[i] for i in old)+coeffs)
                    assert pm(r*(r-1)//2)*f*val>0,(d,r,old,coeffs)
                    p+=1
        print('rank',d,'prefix minors',n,'translated coefficient tests',p)
        assert p==comb(7+d,d)

def minor(d,ordered):
    """Sign for increasing old labels followed by decreasing T. Correct the order."""
    assert len(ordered)==d and len(set(ordered))==d
    u=list(ordered);s=1
    if d==4:
        for i,j in enumerate(u):
            if j>=7:
                a=j-7;u[i]=7+(a^1);s*=pm(a)
    return s*pm(sum(i>j for i,j in choose(u,2)))*flag(d,tuple(sorted(i for i in u if i<7)))

def positive(f):
    return abs(sum(pm(i)*minor(4,f[:i]+f[i+1:]) for i in range(5)))==5

def core():
    """Record all old-label sets satisfying the old parts of both tests."""
    h=Counter();listed=[]
    for a in range(6):
        for f in choose(fixed,a):
            e={pm(sum(i>j for i in f))*flag(6,tuple(sorted(f+(j,))))*flag(6,f)
               for j in fixed if j not in f}
            if len(e)!=1:continue
            co={pm(i)*flag(4,f[:i]+f[i+1:]) for i in range(a)}
            # The empty old set has already failed the K test.
            assert a>0
            if len(co)!=1:continue
            g=pm(a)*co.pop()*flag(4,f) if a<5 else 0
            sign=e.pop()
            listed.append((''.join(map(str,f)),sign,g))
            h[a,sign,g]+=1
    print('old subsets',listed)
    assert h==Counter({(1,1,-1):2,(2,1,-1):2,(2,-1,1):2,(3,1,-1):8,
                       (4,1,-1):4,(4,-1,1):2,(5,1,0):4})
    assert (''.join(map(str,I)),1,0) in listed

def patterns():
    """Count by occupied blocks and the number of free gaps, independently of t."""
    counts=Counter();total=Counter();su=Counter();kp=Counter()
    for k in range(6):
        for f in choose(range(7+2*k),5):
            if len({(i-7)//2 for i in f if i>=7})!=k:continue
            total[k]+=1
            ok=positive(f)
            if ok:total[k,'G']+=1
            sides={minor(6,f+(p,)) for p in range(7+2*k) if p not in f}
            if len(sides)!=1:continue
            # One entirely new block in each gap before, between or after the occupied blocks.
            side=sides.pop()
            old=tuple(i for i in f if i<7)
            r=sum(pm(sum(j>=7+2*b for j in f))*flag(6,old)==side for b in range(k+1))
            kp[k,r]+=1
            if ok:
                counts[k,r]+=1
                su[len(set(I)-set(f)),k,r]+=1
        print('blocks',k,'patterns',total[k],'positive',total[k,'G'],
              'K',[kp[k,r] for r in range(k+2)],'both',[counts[k,r] for r in range(k+2)])
    def numerator(H):
        z=[0]*10
        for (k,r),v in H.items():
            assert 0<=r<=3 or not v
            for j in range(4-r):z[k+j]+=v*pm(j)*comb(3-r,j)
        return z
    assert numerator(counts)==[4,6,-2,2,-2]+[0]*5
    def coefficient(s,t):
        return sum(v*(int(t==k) if r==0 else comb(t-k+r-1,r-1))
                   for (sz,k,r),v in su.items() if sz==s and t>=k)
    for t in range(2,12):
        n=2+2*t
        assert [coefficient(s,t) for s in range(6)]==[1,3,2*n-1,6*n-21,n*n-6*n+10,0]
    print('numerator over (1-z)^3:',numerator(counts),'all templates',sum(total[i] for i in range(6)))

def arc(d,r):return tuple(pm(j+1)*r**j for j in range(d))
def rows(n):
    if n%2 or n<6:raise ValueError('even n >= 6 is required')
    h=BASE+n-2
    P=K+tuple(arc(6,h-j) for j in range(n-2))
    V=G+tuple(tuple(pm(j)*x for x in arc(4,h-(j^1))) for j in range(n-2))
    return P,V

def normalize(vals):
    lo,hi=min(vals),max(vals)
    assert lo<hi
    return [1+(x-lo)/(hi-lo) for x in vals]

def matrices(n):
    P,V=rows(n)
    J=tuple(j for j in range(n+5) if j not in I)
    def replace(mat,i,row):
        return det(mat[:i]+(row,)+mat[i+1:])
    # G[I]: express each outside row using the last four rows of I.
    W=tuple(V[i] for i in I)
    lam=[(-1)**i*det(W[:i]+W[i+1:]) for i in range(5)]
    assert all(v*lam[0]>0 for v in lam)
    AT=[]
    for j in J:
        AT.append(normalize([R(0)]+[R(replace(W[1:],i-1,V[j]),lam[i]) for i in range(1,5)]))
    # K[I]: complete a basis by the first label of J.
    H=tuple(P[i] for i in I+(J[0],))
    den=[replace(H,5,P[j]) for j in J]
    assert all(x*den[0]>0 for x in den)
    B=[normalize([R(-replace(H,i,P[j]),d) for j,d in zip(J,den)]) for i in range(5)]
    return [list(z) for z in zip(*AT)],B,J

def weight(M,acts,support):
    # Minors of differences after positive, independent column denominator clearing.
    from math import lcm
    factors=[lcm(*(z[j].denominator for z in M)) for j in support]
    U=tuple(tuple(int((M[i][j]-M[acts[0]][j])*w) for j,w in zip(support,factors)) for i in acts[1:])
    v=[s*(-1)**t*det(tuple(row[:t]+row[t+1:] for row in U)) for t,s in enumerate(factors)]
    assert all(v)
    if v[0]<0:v=[-z for z in v]
    if min(v)<=0:return
    g=gcd(*v);v=[z//g for z in v]
    vals=[sum(p*row[j] for p,j in zip(v,support)) for row in M]
    assert all(vals[i]==vals[acts[0]] for i in acts)
    if any(z>=vals[acts[0]] for i,z in enumerate(vals) if i not in acts):return
    return [R(z,sum(v)) for z in v]

def check(n,compare=True):
    A,B,J=matrices(n); BT=list(zip(*B))
    found=[];T={tuple(I)}
    for k in range(1,6):
        for R0 in choose(range(5),k):
            for C0 in choose(range(n),k):
                x=weight(BT,C0,R0)
                if x is None:continue
                y=weight(A,R0,C0)
                if y is None:continue
                found.append(dict(rows=R0,columns=C0,x=x,y=y))
                T.add(tuple(sorted([I[i] for i in range(5) if i not in R0]+[J[j] for j in C0])))
    if compare:
        labels=range(n+5)
        U={f for f in choose(labels,5) if positive(f)
           and len({minor(6,f+(i,)) for i in labels if i not in f})==1}
        assert U==T
    assert len(T)==1+len(found)==n*n+2*n-8
    hist=Counter(len(e['rows']) for e in found)
    print('n',n,'#NE',len(found),'by size',[hist[i] for i in range(1,6)],'support sets compared',compare,flush=True)
    det.cache_clear()
    return dict(n=n,A=A,B=B,indexing="zero-based; probabilities on ordered supports only",
                row_labels=I,column_labels=J,N=len(T),selected=sorted(T),equilibria=found)
if __name__=='__main__':
    if not __debug__:raise SystemExit('Run without -O')
    ap=argparse.ArgumentParser()
    ap.add_argument('n',nargs='*',type=int,default=[6,8,10,12])
    ap.add_argument('--finite-only',action='store_true')
    ap.add_argument('--proof-only',action='store_true')
    ap.add_argument('--write',action='store_true')
    ap.add_argument('--matrices-only',action='store_true')
    args=ap.parse_args()
    if not args.finite_only and not args.matrices_only:
        all_radii();core();patterns()
    if args.proof_only:raise SystemExit(0)
    for n in args.n:
        if args.matrices_only:
            A,B,J=matrices(n)
            print(json.dumps(dict(n=n,A=A,B=B),default=str))
            continue
        data=check(n,True)
        if args.write:
            path=Path(__file__).with_name(f'strong_{n}.json')
            with path.open('w',encoding='utf-8',newline='\n') as f:
                json.dump(data,f,default=str,indent=2)
                f.write('\n')
