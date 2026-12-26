"""Single-side certificate verifier. Standard library only, input single.json.
A bit 2**i represents label i. X,Y are independent sets of facets.
"""
import json
from pathlib import Path
from itertools import combinations as C
from math import lcm

def det(M):
    a=[list(r) for r in M]
    u=s=1
    for i in range(len(M)-1):
        p=next((p for p in range(i,len(a)) if a[p][i]),None)
        if p is None:return 0
        if p!=i:a[p],a[i],s=a[i],a[p],-s
        d=a[i][i]
        for j in range(i+1,len(a)):
            for k in range(i+1,len(a)):
                m=d*a[j][k]-a[j][i]*a[i][k]
                assert m%u==0
                a[j][k]=m//u
        u=d
    return s*a[-1][-1]

def points(n):
    assert n>=4
    nodes=[1,2,3,4,*range(9,n+8),-2,-1]
    L=lcm(*nodes)
    return [[1,L//t,t,t*t,t**3,t**4+48*(t==1)] for t in nodes]

def realizing(n):
    p=points(n)
    v=range(n+5)
    D={s:det([p[i] for i in s]) for s in C(v,6)}
    assert all(D.values())
    assert len({s for s in D if D[s]>0})==1
    assert D[0,1,2,3,n+3,n+4]>0
    K=set()
    for f in C(v,5):
        S={(-1)**sum(x>i for x in f)* (1 if D[tuple(sorted(f+(i,)))]>0 else -1) for i in v if i not in f}
        if len(S)==1:K.add(sum(1<<j for j in f))
    assert len(K)==(n+1)*(n+2)
    return K

def check(n=6,path='single.json'):
    d=json.loads((Path(__file__).parent/path).read_text())
    K=realizing(n)
    assert K==set(d['K'])
    X,Y=set(d['X']),set(d['Y'])
    assert len(X)==len(Y) and not X&Y and X|Y<=K
    assert all((u^v).bit_count()>=4 for z in [X,Y] for u,v in C(z,2))
    t=2*len(X)
    assert t>n*n+2
    print('Exact realizable 5-polar, n',n,'facets',len(K),'induced bipartite',len(X),'+',len(Y))
    return K,X,Y

if __name__=='__main__':check()
