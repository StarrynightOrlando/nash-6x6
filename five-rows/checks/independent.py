"""Exact best-reply subdivision audit. Standard library only, no input code imports.
Enumerate each player's upper envelope independently by signed maximal minors.
No Gale, cyclicity, or formula for the expected number is needed for counting.
"""
from pathlib import Path
from itertools import combinations as choose
from fractions import Fraction as R
from math import lcm
from collections import Counter
import json
import sys
ROOT=Path(__file__).resolve().parents[1]

def example(n):
    assert n>=6 and n%2==0
    z=[0]+[v for i in range(1,n+4,2) for v in (i+1,i)]
    A=[[R(2)+R(1 if j%2==1 else -1,z[j]-z[i]) for j in range(5,n+5)] for i in range(5)]
    B=[[R(2)+R(1 if i%2==1 else -1,j-i) for j in range(5,n+5)] for i in range(5)]
    return A,B

def det(M):
    # Fraction-free Bareiss elimination, including det(empty)=1.
    n=len(M)
    if n==0: return 1
    H=list(map(list,M))
    last=sgn=1
    for j in range(n-1):
        if not H[j][j]:
            k=next((k for k in range(j+1,n) if H[k][j]),None)
            if k is None: return 0
            H[j],H[k]=H[k],H[j];sgn=-sgn
        x=H[j][j]
        for k in range(j+1,n):
            for l in range(j+1,n):
                a=x*H[k][l]-H[k][j]*H[j][l]
                assert a%last==0
                H[k][l]=a//last
        last=x
    return sgn*H[-1][-1]

def envelope(M):
    """Strategy support I on rows, best replies J on columns of M."""
    scale=lcm(*(x.denominator for row in M for x in row))
    L=[[int(scale*x) for x in row] for row in M]
    d,h=len(L),len(L[0])
    vertices={}; bases=singular=0
    for k in range(1,min(d,h)+1):
        for I in choose(range(d),k):
            for J in choose(range(h),k):
                bases+=1
                diffs=[[L[i][j]-L[i][J[0]] for i in I] for j in J[1:]]
                w=[(-1)**t*det([row[:t]+row[t+1:] for row in diffs]) for t in range(k)]
                if not any(w):
                    singular+=1
                    continue
                if max(w)<0: w=[-v for v in w]
                if min(w)<=0: continue
                pay=[sum(v*L[i][j] for i,v in zip(I,w)) for j in range(h)]
                assert all(pay[j]==pay[J[0]] for j in J)
                if pay[J[0]]<max(pay): continue
                actual=tuple(j for j,x in enumerate(pay) if x==max(pay))
                assert J==actual,('degenerate',I,J,actual,w)
                vertices[I,J]=tuple(R(x,sum(w)) for x in w)
    return vertices,(bases,singular,len(vertices))

def certify(A,B):
    assert len(A)==len(B) and len({len(v) for v in A+B})==1
    X,left=envelope(B)
    Y,right=envelope(list(zip(*A)))
    eq=[]
    for (I,J),x in X.items():
        y=Y.get((J,I))
        if y is None: continue
        assert min(x+y)>0 and sum(x)==sum(y)==1
        payA=[sum(row[j]*p for j,p in zip(J,y)) for row in A]
        payB=[sum(B[i][j]*p for i,p in zip(I,x)) for j in range(len(A[0]))]
        assert I==tuple(i for i,v in enumerate(payA) if v==max(payA))
        assert J==tuple(j for j,v in enumerate(payB) if v==max(payB))
        eq.append(dict(rows=list(I),columns=list(J),x=list(map(str,x)),y=list(map(str,y))))
    return eq,left,right

def run(n,export=False):
    A,B=example(n)
    path=ROOT/'input'/f'example_5x{n}.json'
    if path.exists():
        supplied=json.loads(path.read_text('utf-8'))
        assert n==supplied['n'] and supplied['indexing']=='zero-based row and column indices, x and y on listed supports'
        for name,M in (('A',A),('B',B)):
            assert [[R(x) for x in row] for row in supplied[name]]==M
    eq,left,right=certify(A,B)
    if path.exists(): assert eq==supplied['equilibria']
    counts=Counter(len(e['rows']) for e in eq)
    print(f'n={n}  bases/singular/envelope vertices: {left} {right}  NE={len(eq)}  supports={[counts[i] for i in range(1,6)]}  input_match={True if path.exists() else "new"}',flush=True)
    assert len(eq)==n*n+1
    if export:
        out=ROOT/'data'/f'example_5x{n}.json'
        out.write_text(json.dumps(dict(n=n,indexing='zero-based row and column indices, x and y on listed supports',A=A,B=B,equilibria=eq),default=str,indent=2)+'\n',encoding='utf-8',newline='\n')
    return len(eq)
if __name__=='__main__':
    if not __debug__: raise SystemExit('Run without -O')
    for n in [int(a) for a in sys.argv[1:] if a!='--export'] or [6,8,10,12]:
        run(n,n==12 and '--export' in sys.argv)
