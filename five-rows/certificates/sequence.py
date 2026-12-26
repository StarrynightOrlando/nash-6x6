"""Nested positive rational 5-by-n games, even n >= 6.
The first n columns remain numerically identical on extension.
Small file; needs only Python 3 standard library to construct the matrices.
Usage: py -B sequence.py 12 > game12.json
Use --audit from the study to compare the bases and all support probabilities.
"""
import json,sys
from fractions import Fraction as R
from pathlib import Path
from collections import Counter

# Fixed linear maps for A and B. B uses the sixth coordinate as a denominator.
P=((0,0,0,0),(-11,14,-27,23),(1,6,17,27),(-19,46,-3,-33),(-29,-14,-13,17))
D=(1,131,39,59,149)
C=((27,137,146,-82,44,1095),
   (144,-41,7,643,-74,-642),
   (291,139,-227,-215,217,381),
   (-315,-55,-160,185,104,-1200),
   (-63,-11,-32,37,-257,-240),
   (54,274,292,-164,88,801))

def dot(row,v):return sum(x*y for x,y in zip(row,v))
def column(j):
    if j<0:raise ValueError('column index must be nonnegative')
    if j==0:
        k,g,s=(1,4,3,-1,0,-1),(-1,-6,1,-6),5
    elif j==1:
        k,g,s=(-1,4,0,-1,-3,0),(2,0,3,1),5
    else:
        u=j+511
        v=u+1 if u%2 else u-1
        k=(-1,u,-u*u,u**3,-u**4,u**5)
        g=tuple((-1)**u*x for x in (-1,v,-v*v,v**3))
        s=v**3
    a=[2+R(dot(r,g),d*s) for r,d in zip(P,D)]
    den=dot(C[5],k)
    assert den>0
    b=[2-R(dot(r,k),den) for r in C[:5]]
    assert min(a+b)>0
    return a,b

def matrices(n):
    if n<6 or n%2:raise ValueError('n must be even and at least 6')
    cols=[column(j) for j in range(n)]
    return [list(map(list,zip(*(v[i] for v in cols)))) for i in [0,1]]

def audit(ns,write=False):
    import strong
    H=tuple(strong.K[i] for i in strong.I+(3,))
    assert [[dot(a,r) for r in H] for a in C]==[[1389*int(i==j) for j in range(6)] for i in range(6)]
    V=tuple(strong.G[i] for i in strong.I)
    weights=[R((-1)**i*strong.det(V[:i]+V[i+1:]),-160) for i in range(5)]
    assert weights[0]==1 and min(weights)>0
    for k in range(4):
        assert sum(weights[i]*V[i][k] for i in range(5))==0
        for l in range(4):
            assert sum(weights[i]*V[i][k]*P[i][l]/D[i] for i in range(1,5))==int(k==l)
    print('K and G fixed coefficient identities checked')
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'checks'))
    from independent import certify
    prev={}
    for n in ns:
        A,B=matrices(n)
        L,H=strong.rows(n)
        directA,directB,J=strong.matrices(n)
        for j in range(n):
            new=j if j<2 else n+1-j
            old=J[new]
            assert dot(C[5],L[old])>0
            assert [B[i][j] for i in range(5)]==[2-R(dot(r,L[old]),dot(C[5],L[old])) for r in C[:5]]
            assert [A[i][j] for i in range(5)]==[2+R(dot(r,H[old]),d*(5 if j<2 else (j+511+(1 if (j+511)%2 else -1))**3)) for r,d in zip(P,D)]
            assert strong.normalize([row[j] for row in A])==[row[new] for row in directA]
        for i,row in enumerate(B):
            assert strong.normalize(row[:2]+row[:1:-1])==directB[i]
        e,l,r=certify(A,B)
        assert len(e)==n*n+2*n-9
        current={(tuple(x['rows']),tuple(x['columns'])):(x['x'],x['y']) for x in e}
        assert len(current)==len(e)
        print('n',n,'Nash',len(current),'by support',sorted(Counter(len(i) for i,j in current).items()))
        if n-2 in prev:
            m=n-2;older=prev[m]
            x,y=matrices(m)
            assert x==[row[:m] for row in A] and y==[row[:m] for row in B]
            stay=current.keys()&older.keys()
            assert all(current[t]==older[t] for t in stay)
            changes=Counter((m in j,m+1 in j) for i,j in current)
            assert changes=={(False,False):m*m-1,(True,False):2*m,(False,True):2*m-4,(True,True):2*m+4}
            assert len(stay)==m*m-1 and len(older)-len(stay)==2*m-8
            print(' from',m,'retained',len(stay),'lost',len(older)-len(stay),'created',len(current)-len(stay),changes)
        prev[n]=current
        if write:
            z=dict(n=n,A=A,B=B,indexing="zero-based; omitted probabilities zero; fixed ascending sequence",equilibria=e)
            Path(__file__).with_name(f'nested_{n}.json').write_text(json.dumps(z,default=str,indent=2)+'\n',encoding='utf-8')
if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    ns=[int(x) for x in sys.argv[1:] if x not in ('--audit','--write')]
    if '--audit' in sys.argv:audit(ns or [6,8,10,12],'--write' in sys.argv)
    else:
        for n in ns or [6]:
            A,B=matrices(n)
            print(json.dumps(dict(n=n,A=A,B=B),default=str,indent=2))
