"""Build exact positive rational matrices for any even n >= 6 and list all NE.
Usage: py -B generate.py 6 8 10 12 --write --compare
Only Python 3.9 standard library; companion files blocks.py and precision.py.
"""
from pathlib import Path
import json
from itertools import combinations as choose
from fractions import Fraction as R
from math import gcd
from collections import Counter
import argparse
from blocks import K,G,minor,positive
from precision import determinant as D

I=(0,1,3,5,6)
def arc(tab,t,h):
    d=len(tab[0])
    x=tuple(sum(t**k*h**(d-1-k)*tab[11+k][j] for k in range(d)) for j in range(d))
    g=gcd(*x)
    return tuple(v//g for v in x)

def arrays(n):
    if n<6 or n%2:raise ValueError('n must be even, n>=6')
    h=2048*n
    P=list(K[:11])
    V=list(G[:11])
    for s in range(n-6):
        P.append(arc(K,s,h))
        V.append(tuple((-1)**s*v for v in arc(G,s^1,h)))
    return P,V

def normalize(vals):
    lo,hi=min(vals),max(vals)
    assert lo<hi
    return [1+(x-lo)/(hi-lo) for x in vals]

def matrices(n):
    P,V=arrays(n)
    J=tuple(j for j in range(n+5) if j not in I)
    def replace(mat,i,row):
        return D(mat[:i]+(row,)+mat[i+1:])
    # G[I]: express each outside row using the last four rows of I.
    W=tuple(V[i] for i in I)
    lam=[(-1)**i*D(W[:i]+W[i+1:]) for i in range(5)]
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
    v=[s*(-1)**t*D(tuple(row[:t]+row[t+1:] for row in U)) for t,s in enumerate(factors)]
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
    assert len(T)==1+len(found)==n*n+4
    hist=Counter(len(e['rows']) for e in found)
    print('n',n,'#NE',len(found),'by size',[hist[i] for i in range(1,6)],'support sets compared',compare,flush=True)
    D.cache_clear()
    return dict(n=n,A=A,B=B,indexing="zero-based; probabilities on ordered supports only",
                row_labels=I,column_labels=J,N=len(T),selected=sorted(T),equilibria=found)
if __name__=='__main__':
    if not __debug__:raise SystemExit('Run without -O')
    ap=argparse.ArgumentParser()
    ap.add_argument('n',nargs='*',type=int,default=[6,8,10,12])
    ap.add_argument('--compare',action='store_true')
    ap.add_argument('--write',action='store_true')
    ap.add_argument('--matrices-only',action='store_true')
    args=ap.parse_args()
    for n in args.n:
        if args.matrices_only:
            A,B,J=matrices(n)
            print(json.dumps(dict(n=n,A=A,B=B),default=str))
            continue
        data=check(n,args.compare)
        if args.write:
            path=Path(__file__).with_name(f'family_{n}.json')
            with path.open('w',encoding='utf-8',newline='\n') as f:
                json.dump(data,f,default=str,indent=2)
                f.write('\n')
