"""Independent flag and ordinary-generating-function verification of blocks.py.
Only the standard library. The source of blocks.py is never executed.
"""
from pathlib import Path
from itertools import combinations as combinations,permutations
from collections import Counter
from math import comb, prod
import ast,sys

KA=(
 (-5,9,-4,9,-1,7),(4,-8,-3,-3,-9,9),(-8,-5,-8,-9,6,7),(-3,-4,-2,7,-9,5),
 (-9,-7,-8,-2,-2,9),(-1,4,-6,-9,9,6),(8,1,3,-9,-8,6),(0,4,9,-6,-7,7),
 (-6,4,9,-1,-1,5),(-2,-6,9,5,7,6),(7,6,-4,0,9,9),
 (8,-8,3,9,6,7),(9,5,-8,6,-5,2),(-6,9,-2,2,-3,1),(-9,-9,-5,1,-1,0),
 (4,-5,-2,-9,-6,2),(0,0,0,0,0,1))
GA=(
 (-5,-1,3,-2),(-1,-4,2,-5),(-3,3,-5,-1),(-3,4,-5,-1),
 (2,-1,5,5),(3,5,-1,5),(-5,-4,-2,4),(5,1,0,0),
 (3,-5,-3,2),(1,5,5,-4),(2,0,-5,-3),
 (4,-5,-3,0),(2,-3,1,-5),(-2,-3,-3,5),(5,1,2,-3))
def check_source():
    path=Path(__file__).resolve().parents[2]/'certificates/blocks.py'
    if path.exists():
        z=ast.parse(path.read_text(encoding="utf-8-sig"))
        rows={t.targets[0].id:ast.literal_eval(t.value) for t in z.body if isinstance(t,ast.Assign)
              and isinstance(t.targets[0],ast.Name) and t.targets[0].id in ('K','G')}
        assert rows==dict(K=KA,G=GA)
        print("literal row tables agree")
    assert all(r[-1]>0 for r in KA[:12]) and all(r[-1]>=0 for r in KA)
    assert max(abs(j) for r in KA+GA for j in r)<=9

def parity(w):
    return -1 if sum(u>v for u,v in combinations(w,2))&1 else 1

terms={n:tuple((p,parity(p)) for p in permutations(range(n))) for n in (4,6)}
def determinant(M):
    value=0
    for p,s in terms[len(M)]:
        for i,j in enumerate(p):s*=M[i][j]
        value+=s
    return value

def tables():
    D={}
    for M in (KA,GA):
        d=len(M[0])
        for r in range(d+1):
            values=[]
            for old in combinations(range(11),d-r):
                value=determinant([M[i] for i in old]+list(M[11:11+r]))
                assert value
                D[d,old]=1 if value>0 else -1
                values.append(value)
            print("flag",d,r,"negative",sum(v<0 for v in values),"positive",sum(v>0 for v in values),"minimum absolute",min(map(abs,values)))
    return D

def circuit_and_support(t,D):
    # Labels in t are increasing, without unoccupied blocks.
    old=tuple(j for j in t if j<11)
    tail=tuple(j-11 for j in t if j>=11)
    # First test Gale positivity directly by the five signed minors.
    dep=[]
    for p,omitted in enumerate(t):
        kept=tuple(j for j in old if j!=omitted)
        u=tuple(i for i in tail if i+11!=omitted)
        flip=sum(u)+sum(i%2==0 and i+1 in u for i in u)
        dep.append((-1)**(p+flip)*D[4,kept])
    active=(abs(sum(dep))==5)
    # Orient the first support by appending an old point. Old points all
    # precede the cluster. Inserting a free test row after the j-th block
    # moves it past exactly the occupied rows to its right.
    sides={(-1)**sum(a>x for a in t)*D[6,tuple(sorted(old+(x,)))] for x in range(11) if x not in old}
    if len(sides)!=1:return active,None
    side=sides.pop()
    k=(1+max(tail)//2) if tail else 0
    for u in range(2*k):
        if u not in tail:
            if side!=(-1)**sum(v>u for v in tail)*D[6,old]:return active,None
    r=sum(side==(-1)**sum(v>=2*i for v in tail)*D[6,old] for i in range(k+1))
    return active,r

def histogram(D):
    all_patterns=Counter();pos=Counter();kept=Counter();both=Counter()
    rowlabels=frozenset((0,1,3,5,6))
    size=[Counter() for _ in range(6)]
    for k in range(6):
        for f in combinations(range(11+2*k),5):
            if len(set((x-11)//2 for x in f if x>=11))!=k:continue
            all_patterns[k]+=1
            g,r=circuit_and_support(f,D)
            if g:pos[k]+=1
            if r is not None:
                kept[k,r]+=1
                if g:
                    both[k,r]+=1
                    size[len(rowlabels.difference(f))][k,r]+=1
        print("occupied",k,"patterns",all_patterns[k],"G positive",pos[k],
              "facets by free gaps",[kept[k,r] for r in range(k+2)],
              "both",[both[k,r] for r in range(k+2)])
    return kept,both,size

def numerator(H):
    # Multiply the power series by (1-x)^6, exactly over Z[x].
    w=Counter()
    for (k,r),c in H.items():
        for j in range(7-r):w[k+j]+=c*(-1)**j*comb(6-r,j)
    return [w[i] for i in range(12)]
def target(c,b,a):
    # target coefficient sequence c+b*t+a*t*t.
    f=[c,b+a-2*c,c-b+a]
    for _ in range(3): f=[x-y for x,y in zip(f+[0],[0]+f)]
    return f+[0]*(12-len(f))

def audit():
    check_source();D=tables();assert len(D)==1486+562
    F,S,size=histogram(D)
    print("facets numerator",numerator(F))
    print("selected numerator",numerator(S))
    assert numerator(F)==target(54,30,4)
    assert numerator(S)==target(40,24,4)
    for h,(a,b,c) in enumerate([(1,0,0),(2,0,0),(11,0,0),(18,16,0),(8,8,2),(0,0,2)]):
        assert numerator(size[h])==target(a,b,c)
        print("support",h,"coefficients in 1,t,t^2:",a,b,c)
    print("OK all t >= 0")
    return D

if __name__=="__main__":
    if not __debug__:raise SystemExit('Run with assertions enabled')
    audit()
