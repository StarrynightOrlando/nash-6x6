"""A two-row block construction of nondegenerate 5-by-n games, even n >= 6.
This file is a stand-alone exact checker of the infinite-family arithmetic.
No data files, imported search code, randomness, or floating point operations.
"""
from functools import lru_cache
from itertools import combinations as choose, product
from collections import Counter
from math import comb

# 11 fixed homogeneous rows, then the 6 coefficients of a polynomial arc.
K = (
 (-5,9,-4,9,-1,7), (4,-8,-3,-3,-9,9), (-8,-5,-8,-9,6,7),
 (-3,-4,-2,7,-9,5), (-9,-7,-8,-2,-2,9), (-1,4,-6,-9,9,6),
 (8,1,3,-9,-8,6), (0,4,9,-6,-7,7), (-6,4,9,-1,-1,5),
 (-2,-6,9,5,7,6), (7,6,-4,0,9,9),
 (8,-8,3,9,6,7), (9,5,-8,6,-5,2), (-6,9,-2,2,-3,1),
 (-9,-9,-5,1,-1,0), (4,-5,-2,-9,-6,2), (0,0,0,0,0,1)
)
# 11 fixed rank-four vectors, then the 4 coefficients of another arc.
G = (
 (-5,-1,3,-2), (-1,-4,2,-5), (-3,3,-5,-1), (-3,4,-5,-1),
 (2,-1,5,5), (3,5,-1,5), (-5,-4,-2,4), (5,1,0,0),
 (3,-5,-3,2), (1,5,5,-4), (2,0,-5,-3),
 (4,-5,-3,0), (2,-3,1,-5), (-2,-3,-3,5), (5,1,2,-3)
)
fixed = tuple(range(11))

def det(M):
    if not M: return 1
    return sum((-1)**j*x*det([row[:j]+row[j+1:] for row in M[1:]])
               for j,x in enumerate(M[0]) if x)

@lru_cache(None)
def flag(d, old):
    tab=K if d==6 else G
    # Remaining entries are the first d-len(old) rows of the corresponding arc.
    D=det([tab[i] for i in old]+list(tab[11:11+d-len(old)]))
    assert D!=0, (d,old)
    return 1 if D>0 else -1

def minor(d,ordered):
    """Sign of the leading term. Primary label index is independent of total n."""
    assert len(ordered)==d and len(set(ordered))==d
    ind=list(ordered)
    sg=1
    if d==4:
        for i,j in enumerate(ind):
            if j>=11:
                s=j-11
                sg*=(-1)**s
                ind[i]=11+(s^1)
    sg*=(-1)**sum(x>y for x,y in choose(ind,2))
    return sg*flag(d,tuple(sorted(i for i in ind if i<11)))

def positive(f):
    v=[(-1)**i*minor(4,f[:i]+f[i+1:]) for i in range(5)]
    return len(set(v))==1

def block(i):
    return (11+2*i,12+2*i)

def templates():
    # Odd-numbered blocks 1,3,...,2k-1 are occupied. Even-numbered ones
    # represent the k+1 possibly empty gaps.
    for k in range(6):
        for states in product((1,2,3),repeat=k):
            occupied=tuple(x for i,s in enumerate(states)
                           for j,x in enumerate(block(2*i+1)) if s&(1<<j))
            if len(occupied)>5: continue
            for old in choose(fixed,5-len(occupied)):
                yield k,old+occupied

def tally():
    counts=Counter()
    total=Counter()
    for k,f in templates():
        total[k]+=1
        if not positive(f):continue
        total[k,'positive']+=1
        def ok(j):return minor(6,f+(j,))==side
        side=minor(6,f+(next(j for j in fixed if j not in f),))
        required=fixed+tuple(j for i in range(k) for j in block(2*i+1))
        if not all(ok(j) for j in required if j not in f):continue
        r=sum(all(ok(j) for j in block(2*i)) for i in range(k+1))
        counts[k,r]+=1
    return counts,total

def number(counts,t):
    # For r=0 all gaps are forced empty.
    return sum(c*(int(t==k) if r==0 else comb(t-k+r-1,r-1))
               for (k,r),c in counts.items() if t>=k)

def verify():
    assert min(row[-1] for row in K[:12])>0
    assert min(row[-1] for row in K[11:])>=0
    for d in (6,4):
        for r in range(d+1):
            v=Counter(flag(d,f) for f in choose(fixed,d-r))
            print('rank',d,'arc rows',r,'negative',v[-1],'positive',v[1])
    counts,total=tally()
    print('k   templates  positive  allowed by r=0..6')
    for k in range(6):print(k,total[k],total[k,'positive'],[counts[k,r] for r in range(7)])
    print('nonzero histogram',sorted(counts.items()))
    # Both sides are polynomials of degree at most five for t>=6.
    for t in range(12):
        n=6+2*t
        z=number(counts,t)
        print('t',t,'n',n,'pairs',z,'actual equilibria',z-1)
        assert z==n*n+4,(n,z)
    return counts

if __name__=='__main__':
    if not __debug__:raise SystemExit('Run without -O')
    verify()
