"""Fixed integer calculations for the signed edge-facet matrices in the English appendix.
No symbolic algebra library, float routines or exhaustive polytope data.
"""
from pathlib import Path
from itertools import combinations as C
from fractions import Fraction
from collections import Counter
from signed_moments import exact_rank, signed, moments, bits, cells, strong
def prefix(H):
    return strong.flag(6,tuple(sorted(H)))
def eligible(H):
    v={(-1)**sum(i>j for i in H)*prefix(H+(j,))*prefix(H)
       for j in range(7) if j not in H}
    return next(iter(v)) if len(v)==1 else 0
def cores(k,e):
    return [I for I in C(range(7),k)if eligible(I)==e]
def u(a,b,c,d,odd):
    w,f,g,h,F,G,H=d
    return (a,a-w if odd else a+w,b,c,a+(F if odd else f),
            b+(G if odd else g),c+(H if odd else h))
def constraints(v,k):
    edge=dict(zip(C(range(7),2),v[:21]))
    def phi(I):return sum(edge[g] for g in C(I,2))
    shifts=v[21:28];eta=v[28]
    left=u(*v[29:32],shifts,0)
    right=u(*v[32:35],shifts,1)
    U0=u(0,0,0,shifts,0);U1=u(0,0,0,shifts,1)
    l=phi((0,3))+left[0]+left[3]
    r=phi((0,2))+right[0]+right[2]
    omega=left[2]+left[3]+right[2]+right[3]+l+r
    glast=-sum(left[j]+right[j]for j in [0,2,3])-eta+k*omega
    rows=[]
    for I in cores(5,1):rows.append(phi(I))
    for e,endpoint in ((1,right),(-1,left)):
        for I in cores(4,e):rows.append(phi(I)+sum(endpoint[i]for i in I))
    for I in cores(3,1):rows.append(phi(I)+sum(U0[i]+U1[i]for i in I)-eta)
    rows.append(phi((1,2))+right[1]+right[2]-r)
    rows.append(phi((1,3))+left[1]+left[3]-l)
    for I in cores(3,-1):rows.append(phi(I)+sum(left[i]+right[i]for i in I)+glast)
    assert len(rows)==32
    return rows,omega
def reduction():
    for i in range(1,6):
        print('size',i,'plus',cores(i,1),'minus',cores(i,-1))
    T=[[int(i in t)for i in range(7)]+[1]for t in cores(3,1)]
    assert exact_rank(T)==5
    for y in ((-1,-1,1,0,-1,1,0,0),(-1,-1,0,1,-1,0,1,0),(-1,-1,0,0,-1,0,0,1)):
        assert all(not sum(a*b for a,b in zip(y,x))for x in T)
    X=[];o=[]
    for i in range(35):
        v=[int(i==j)for j in range(35)]
        col,om=constraints(v,0);X.append(col);o.append(om)
        plus,o2=constraints(v,1);assert om==o2
        assert plus[:-2]==col[:-2] and [q-w for q,w in zip(plus[-2:],col[-2:])]==[om,om]
    H=list(zip(*X));B=H[:-2]
    a,b,c=exact_rank(B),exact_rank(H),exact_rank(B+[o])
    print('coefficient ranks triple,base,constant,with omega',5,a,b,c)
    assert (a,b,c)==(26,26,27)
def mask(S):return sum(1<<x for x in S)
def given(m):
    V=(1<<m)-1
    Z=m-1
    fixed={'01257':('12',1),'0127z':('02',-1),'01345':('0',-1),'0134z':('0',1),
           '0137z':('0',-1),'02567':('2',1),'0345z':('4z',-1),'0456z':('4z',1),
           '23456':('23',-1),'23457':('2',1),'2346z':('23',1),'24567':('2',-1)}
    convert=lambda word:mask(Z if v=='z' else int(v) for v in word)
    B={convert(s):(convert(u),t)for s,(u,t)in fixed.items()}
    path=[7,3]
    for a in range(8,m-1,2):path.extend((a+1,a))
    path.extend((2,Z))
    assert len(path)==m-5 and len(set(path))==m-5
    for i in range(0,len(path)-3,2):
        for x in range(2):
            B[mask([x]+path[i:i+4])]=(mask([path[i],path[i+3]]),(-1)**x)
    assert len(B)==m+5
    return B,path
def restrict(m):
    Z,bad,c=signed(m)
    B,path=given(m)
    assert {f:(sum(f^g for g in v),Z[f])for f,v in bad.items()}==B
    # All tested formulas use the coherent orientation [F,j]_K.
    V=(1<<m)-1
    mu=moments(V,c)
    def plus(S):
        A=[{e:1}for e in cells(S&~3,2)]
        A.append({3:1})
        A.extend({1|j:1,2|j:1}for j in bits(S&~3))
        return A
    def opposite(i):return {1|(1<<i):1,2|(1<<i):-1}
    core=255|1<<(m-1)
    fixed=plus(core)+[opposite(k)for k in (4,5,6)]
    fixed.append({edge:s*(-1)**(i+1)for i,x in enumerate(path)for edge,s in opposite(x).items()})
    assert len(fixed)==33
    def multiply(P,Q):return sum(v*w*mu[i|j] for i,v in P.items() for j,w in Q.items())
    matrix=[[multiply(u,v)for v in fixed]for u in fixed]
    rank=exact_rank(matrix)
    assert rank==20
    for r in plus(V):
        if any(k&~core for k in r):
            assert not any(multiply(r,s)for s in fixed+plus(V))
    print('ground size',m,'omissions',len(bad),'restricted dimension',len(matrix),'restricted rank',rank)
    return matrix
if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    reduction()
    small=restrict(11)
    for m in (13,15,17):assert restrict(m)==small
    print('OK all fixed ranks and diagnostic constancy checks')
