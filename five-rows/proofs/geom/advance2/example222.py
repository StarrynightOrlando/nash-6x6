"""Exact 5 x 10 example with a 2:2, 2:2, 2:2 star and a complete first graph.
Run py -B example222.py [--write]. Python 3.9+ standard library only.
The local witness is not a claim about an optimum.
"""
from itertools import combinations as C
from collections import Counter
from math import gcd,lcm
from fractions import Fraction as Q
from pathlib import Path
import json,sys

def arrays():
    h=[-841431,585766,17398,-89741,406948,977873,989960,980307,-257174,-177223,523877,-200000,0,0]
    t=list(range(0,22,2))+[1,-4,-2]
    K=[[1,x,x*x,x**3,x**4,y*(x+2)*(x+4)]for x,y in zip(t,h)]
    K.append([10**8*(a[12]+a[13])-1000*(a[0]+a[1]+a[11])+a[2]for a in zip(*K)])
    base=[[0,1,-2],[-2,0,1],[2,-1,0]]
    rays=[base[k]for k in [0,1,2,1,0,2,1,0,2,1,2]]+[[1,-2,0],[0,2,-1],[-1,0,2]]
    w=[-667,326,-978,-723,197,548,384,19,-629,343,685,762,193,-839]
    G=[[1000*x+y for x,y in zip(g,(1,j+1,(j+1)**2))]+[w[j]-400] for j,g in enumerate(rays)]
    G.append([0,0,0,1])
    return K,G

def det(M):
    if not M:return 1
    n=len(M)
    a=[list(r)for r in M]
    old=sign=1
    for i in range(n-1):
        p=next((k for k in range(i,n) if a[k][i]),None)
        if p is None:return 0
        if p!=i:a[p],a[i],sign=a[i],a[p],-sign
        for j in range(i+1,n):
            for k in range(i+1,n):
                a[j][k],r=divmod(a[j][k]*a[i][i]-a[j][i]*a[i][k],old)
                assert not r
        old=a[i][i]
    return sign*a[-1][-1]

def minors(A):
    d=len(A[0])
    V={t:det([A[i]for i in t])for t in C(range(len(A)),d)}
    assert all(V.values())
    return V
def proper(K,h):
    v=range(len(K))
    return {f for f in C(v,5) if len({(-1)**sum(i>j for i in f)*(1 if h[tuple(sorted(f+(j,)))]>0 else -1)for j in v if j not in f})==1}
def signs(f,h):
    return [(-1)**i*(1 if h[f[:i]+f[i+1:]]>0 else -1) for i in range(len(f))]
def skeleton(F,k):return {q for f in F for q in C(f,k)}

def matrices(K,G,I,J):
    def norm(U):
        a,b=min(U),max(U)
        assert a<b
        return [1+(v-a)/(b-a)for v in U]
    def replace(T,i,w):return det(T[:i]+[w]+T[i+1:])
    W=[G[i]for i in I]
    L=[(-1)**i*det(W[:i]+W[i+1:]) for i in range(5)]
    assert all(x*L[0]>0 for x in L)
    A=[norm([Q(0)]+[Q(replace(W[1:],i-1,G[j]),L[i])for i in range(1,5)])for j in J]
    H=[K[i]for i in I+(J[0],)]
    D=[replace(H,5,K[j])for j in J]
    assert all(x*D[0]>0 for x in D)
    B=[norm([Q(-replace(H,i,K[j]),v)for j,v in zip(J,D)])for i in range(5)]
    return [list(r) for r in zip(*A)],B

def responses(M):
    # Multiplication of an opponent column after subtracting a constant
    # rescales the corresponding probability. Undo the multiplier below.
    d,n=len(M),len(M[0])
    scale=[lcm(*(M[i][j].denominator for i in range(d)))for j in range(n)]
    U=[[int(v*scale[j])for j,v in enumerate(row)]for row in M]
    R={}
    for k in range(1,min(d,n)+1):
        for I in C(range(d),k):
            for J in C(range(n),k):
                T=[[U[i][j]-U[I[0]][j] for j in J] for i in I[1:]]
                a=[(-1)**z*det([r[:z]+r[z+1:]for r in T])for z in range(k)]
                assert all(a)
                if a[0]<0:a=[-x for x in a]
                if min(a)<=0:continue
                h=[sum(x*row[j]for x,j in zip(a,J))for row in U]
                assert all(h[i]==h[I[0]]for i in I)
                if max(h)>h[I[0]]:continue
                assert all(h[i]<h[I[0]] for i in range(d)if i not in I)
                w=[scale[j]*x for x,j in zip(a,J)]
                R[I,J]=[Q(x,sum(w))for x in w]
    # Any k+1 ties on a k-support would make this difference determinant zero.
    # These minors were already checked above for k+1 <= n.
    if d>n:
        for I in C(range(d),n+1):
            assert det([[v-w for v,w in zip(U[i],U[I[0]])]for i in I[1:]])
    return R

def main():
    K,G=arrays();assert all(r[0]>0 for r in K)
    h,g=minors(K),minors(G)
    print('minimum absolute determinants K,G',min(map(abs,h.values())),min(map(abs,g.values())))
    F=proper(K,h)
    base=proper(K[:-1],h)
    W={f[:-1] for f in F if f[-1]==14}
    V=base-F
    assert (len(F),len(skeleton(F,2)),len(W),len(base),len(V))==(132,105,41,110,19)
    assert all(12 in f and 13 in f for f in V)
    boundary=Counter(t for f in V for t in C(f,4))
    assert max(boundary.values())==2 and W=={t for t,d in boundary.items()if d==1}
    assert skeleton(W,2)==skeleton(V,2)
    assert len(skeleton(W,1))==14
    print('facets,edges,link tetrahedra,visible cells,interior edges',len(F),105,len(W),len(V),0)
    projected=minors([r[:3]for r in G[:14]])
    bad={f:signs(f,projected)for f in W if abs(sum(signs(f,projected)))<4}
    pairs=[{0,12},{1,13},{2,11}]
    assert set(bad)=={tuple(sorted(x|y))for x,y in C(pairs,2)}
    for f in sorted(bad):
        row=dict(zip(f,bad[f]))
        assert sum(bad[f])==0
        for pair in pairs:
            if pair<=set(f):assert {row[i]for i in pair}=={-1,1}
        print('2:2 exception',f,bad[f])
    S={f for f in F if abs(sum(signs(f,g)))==5}
    old={f[:-1]for f in S if f[-1]==14}
    assert len(S)==46 and old==W-set(bad) and len(old)==38
    count=[sum(i in f for f in S)for i in range(15)]
    assert all(0<v<len(S)for v in count)
    print('selected including artificial',len(S),'incidences',count)
    by6=Counter(tuple(sorted(f+(i,)))for f in F for i in range(15)if i not in f)
    assert sum(max(0,v-2) for v in by6.values())==52
    print('one-side clique demands',52,'so u>=26 for this K')
    I=min(S);J=tuple(i for i in range(15)if i not in I)
    A,B=matrices(K,G,I,J)
    Y=responses(A);X=responses(list(zip(*B)))
    Z=set();eq=[]
    for (R,C0),y in Y.items():
        if (C0,R) not in X:continue
        x=X[C0,R]
        p=[sum(row[j]*v for j,v in zip(C0,y))for row in A]
        q=[sum(B[i][j]*v for i,v in zip(R,x))for j in range(10)]
        assert {i for i,z in enumerate(p) if z==max(p)}==set(R)
        assert {j for j,z in enumerate(q) if z==max(q)}==set(C0)
        Z.add(tuple(sorted([I[i]for i in range(5)if i not in R]+[J[j]for j in C0])))
        eq.append(dict(rows=R,columns=C0,x=x,y=y))
    assert len(eq)==45 and Z==S-{I}
    print('actual equilibria',len(eq),'histogram',sorted(Counter(len(t['rows'])for t in eq).items()))
    return dict(n=10,N=46,K=K,G=G,row_labels=I,column_labels=J,A=A,B=B,selected=sorted(S),
                star=14,pairs=[sorted(p) for p in pairs],link_exceptions=sorted(bad),equilibria=eq)
if __name__=='__main__':
    if not __debug__:raise SystemExit('keep assertions enabled')
    d=main()
    if '--write' in sys.argv:Path(__file__).with_suffix('.json').write_text(json.dumps(d,default=str,indent=2),encoding='utf-8')
