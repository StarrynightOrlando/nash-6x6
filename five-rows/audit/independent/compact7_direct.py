"""Build the compact7 game by two explicit row-basis solves. Verify all equilibrium
supports from payoffs and check actual integer determinant signs independently.
Usage: py -B compact7_direct.py [n ...] [--save]
"""
from compact7_audit import KA,GA
from compact7_radius import det
from fractions import Fraction as R
from itertools import combinations as choose
from collections import Counter
import json,pathlib,sys
from countercheck import clear,solve
HERE=pathlib.Path(__file__).resolve().parent
I=(0,1,2,5,6)

def array(T,n,q):
    d=len(T[0])
    H=list(T[:7])
    for s in range(n-2):
        u=q+(n-2)-((s^1) if d==4 else s)
        assert u>q
        H.append(tuple((-1)**((s if d==4 else 0)+j+1)*u**j for j in range(d)))
    return H

def expression(base,z):
    # Solve u^T base = z^T.
    n=len(z)
    B=[list(map(R,r)) for r in zip(*base,z)]
    for j in range(n):
        pos=next(i for i in range(j,n) if B[i][j])
        B[j],B[pos]=B[pos],B[j]
        B[j]=[v/B[j][j] for v in B[j]]
        for k in range(n):
            if k!=j:
                q=B[k][j]
                B[k]=[a-q*b for a,b in zip(B[k],B[j])]
    u=[r[-1] for r in B]
    assert all(sum(a*base[i][j] for i,a in enumerate(u))==z[j] for j in range(n))
    return u

def matrix_game(n,q=512):
    assert n>=6 and n%2==0
    K=array(KA,n,q);G=array(GA,n,q);V=tuple(range(n+5));J=tuple(i for i in V if i not in I)
    assert all(k[1]>0 for k in K)
    baseK=[K[i] for i in I+(J[0],)];baseG=[G[i] for i in I[1:]]
    weights=[R(1)]+[-x for x in expression(baseG,G[I[0]])]
    assert min(weights)>0
    A=[];B=[]
    for j in J:
        z=expression(baseK,K[j]);assert z[-1]>0
        B.append([-u/z[-1] for u in z[:-1]])
        v=[R(0)]+expression(baseG,G[j])
        A.append([a/b for a,b in zip(v,weights)])
    return list(map(list,zip(*A))),list(map(list,zip(*B))),K,G,J

def direct_selection(K,G):
    n=len(K);V=range(n)
    tableK={u:det([K[i] for i in u]) for u in choose(V,6)}
    tableG={u:det([G[i] for i in u]) for u in choose(V,4)}
    assert all(tableK.values()) and all(tableG.values())
    F=set();S=set()
    for a in choose(V,5):
        sides={(-1)**sum(j>i for j in a)*tableK[tuple(sorted(a+(i,)))]>0 for i in V if i not in a}
        if len(sides)!=1:continue
        F.add(a)
        if len({(-1)**k*tableG[a[:k]+a[k+1:]]>0 for k in range(5)})==1:S.add(a)
    return F,S

def check(n,save=False):
    A,B,K,G,J=matrix_game(n)
    F,S=direct_selection(K,G)
    assert len(F)==(n+1)*(n+2) and len(S)==n*n+2*n-8
    print("case",n,"facets",len(F),"positive facets",len(S),flush=True)
    found=solve(clear(A),clear(B))
    actual={tuple(sorted([I[k] for k in range(5) if k not in a]+[J[v] for v in b])) for a,b in found}
    assert len(actual)==len(found) and actual==S-{I}
    sizes=Counter(len(a) for a,b in found)
    assert [sizes[i] for i in range(1,6)]==[3,2*n-1,6*n-21,n*n-6*n+10,0]
    print("exact match",n,len(found),flush=True)
    if save:
        eq=[dict(rows=a,columns=b,x=x,y=y) for (a,b),(x,y) in found.items()]
        obj=dict(n=n,A=A,B=B,row_labels=I,column_labels=J,N=len(S),selected=sorted(S),equilibria=eq)
        (HERE/f"raw_compact7_{n}.json").write_text(json.dumps(obj,default=str,indent=2)+'\n')
if __name__=="__main__":
    if not __debug__:raise SystemExit("Run with assertions enabled")
    for n in [int(a) for a in sys.argv[1:] if a!='--save'] or (6,8,10,12):check(n,'--save' in sys.argv)

