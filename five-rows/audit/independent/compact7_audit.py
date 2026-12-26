"""Independent flag and ordinary-generating-function verification of compact7.json.
Only the standard library. The source of the search is never executed.
"""
from pathlib import Path
from itertools import combinations as combinations,permutations
from collections import Counter
from math import comb

import json
CORE=json.loads((Path(__file__).resolve().parents[2]/'certificates/compact7.json').read_text(encoding="utf-8-sig"))
def matrix(name):
    T=tuple(tuple(r) for r in CORE[name]);d=len(T[0])
    arc=tuple(tuple((-1)**j*int(i+j==d-1) for i in range(d)) for j in range(d))
    return T+arc
KA=matrix("K");GA=matrix("G")
def check_source():
    assert len(KA)==13 and len(GA)==11
    assert min(r[1] for r in KA[:7])>0
    assert max(abs(j) for h in KA+GA for j in h)<=6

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
            for old in combinations(range(7),d-r):
                value=determinant([M[i] for i in old]+list(M[7:7+r]))
                assert value
                D[d,old]=1 if value>0 else -1
                values.append(value)
            print("flag",d,r,"negative",sum(v<0 for v in values),"positive",sum(v>0 for v in values),"minimum absolute",min(map(abs,values)))
    return D

def circuit_and_support(t,D):
    # Labels in t are increasing, without unoccupied blocks.
    old=tuple(j for j in t if j<7)
    tail=tuple(j-7 for j in t if j>=7)
    # First test Gale positivity directly by the five signed minors.
    dep=[]
    for p,omitted in enumerate(t):
        kept=tuple(j for j in old if j!=omitted)
        u=tuple(i for i in tail if i+7!=omitted)
        flip=sum(u)+sum(i%2==0 and i+1 in u for i in u)
        dep.append((-1)**(p+flip)*D[4,kept])
    active=(abs(sum(dep))==5)
    # Orient the first support by appending an old point. Old points all
    # precede the cluster. Inserting a free test row after the j-th block
    # moves it past exactly the occupied rows to its right.
    sides={(-1)**sum(a>x for a in t)*D[6,tuple(sorted(old+(x,)))] for x in range(7) if x not in old}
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
    rowlabels=frozenset((0,1,2,5,6))
    size=[Counter() for _ in range(6)]
    for k in range(6):
        for f in combinations(range(7+2*k),5):
            if len(set((x-7)//2 for x in f if x>=7))!=k:continue
            all_patterns[k]+=1
            g,r=circuit_and_support(f,D)
            if g:pos[k]+=1
            if r is not None:
                kept[k,r]+=1
                if g:
                    if k==0:print("old matching set",f,"r",r)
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
def target(c,b,a,e0=0,e1=0):
    # target coefficient sequence c+b*t+a*t*t.
    f=[c,b+a-2*c,c-b+a]
    for _ in range(3): f=[x-y for x,y in zip(f+[0],[0]+f)]
    f=f+[0]*(12-len(f))
    for j in range(7):
        f[j]+=e0*(-1)**j*comb(6,j)
        f[j+1]+=e1*(-1)**j*comb(6,j)
    return f

def compare_flags(D):
    path=Path(__file__).resolve().parents[2]/'certificates/core7.json'
    if not path.exists():return
    orig=json.loads(path.read_text(encoding="utf-8-sig"))
    for (d,J),sg in D.items():
        w=orig['K' if d==6 else 'G']
        # A leading prefix plus the signed reverse unit basis has exactly
        # the sign of the principal prefix of columns on the selected rows.
        if J:
            a=[[w[j][r] for r in range(len(J))] for j in J]
            q=0
            for v in permutations(range(len(J))):
                t=parity(v)
                for i,j in enumerate(v):t*=a[i][j]
                q+=t
            assert sg*q>0
        else:assert sg==1
    print("core7/compact7 prefix signs agree on",len(D),"subsets")

def audit():
    check_source();D=tables();print("total flags",len(D))
    F,S,size=histogram(D)
    print("facets numerator",numerator(F))
    print("selected numerator",numerator(S))
    assert len(D)==226
    compare_flags(D)
    assert numerator(F)==target(12,14,4)
    assert numerator(S)==target(0,12,4,4,2)
    for i,h in enumerate([(1,0,0,0,0),(3,0,0,-1,0),(3,4,0,-2,0),(-9,12,0,9,2),(2,-4,4,-2,0),(0,0,0,0,0)]):
        assert numerator(size[i])==target(*h)
        print("support",i,"constant/linear/quadratic, corrections t=0,1",h)
    print("OK all t >= 2; 4*t^2+12*t matched sets")
    return D
if __name__=="__main__":
    if not __debug__:raise SystemExit("Run with assertions enabled")
    audit()


