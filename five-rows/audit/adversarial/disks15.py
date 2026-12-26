"""Exploratory normal-disk enumerator for two fourfold partner pairs."""
from functools import lru_cache
from itertools import combinations,product
from collections import Counter,defaultdict
from time import process_time

@lru_cache(None)
def disks(cycle,k):
    """Boundary has numbers 0..l-1; all proper 3-colorings force next color.
    Fresh labels l..l+k-1 appear in order of recursive discovery.
    """
    if len(cycle)==2:
        return (((),()),) if not k else ()
    if any(a==b for a,b in zip(cycle,cycle[1:]+cycle[:1])):return ()
    n=len(cycle)
    col=3-cycle[0]-cycle[1]
    result=[]
    if k:
        for rest,newc in disks((cycle[0],col,*cycle[1:]),k-1):
            # first edge 0-1 was just filled; it may not be reused.
            mapping=[0,n,*range(1,n),*range(n+1,n+k)]
            if any(0 in f and 2 in f for f in rest):continue
            t=tuple(tuple(sorted(mapping[i] for i in tri)) for tri in rest)
            result.append((((0,1,n),*t),(col,*newc)))
    for z in range(2,n):
        if cycle[z]!=col:continue
        for a in range(k+1):
            first=(cycle[0],*cycle[z:]);second=cycle[1:z+1]
            A=disks(first,a)
            B=disks(second,k-a)
            aa=[0,*range(z,n),*range(n,n+a)]
            bb=[*range(1,z+1),*range(n+a,n+k)]
            for (f,fc),(g,gc) in product(A,B):
                ts=tuple(tuple(sorted(aa[i] for i in t)) for t in f)
                us=tuple(tuple(sorted(bb[i] for i in t)) for t in g)
                result.append((((0,1,z),*ts,*us),(*fc,*gc)))
    return tuple(result)


def check(c,k):
    n=len(c)
    colls=disks(c,k)
    patterns=Counter()
    for ds,new in colls:
        d=tuple(sorted(ds))
        cc=c+new
        assert len(d)==2*k+2 and len(set(d))==len(d)
        assert set.union(set(),*(set(f) for f in d))==set(range(4+k))
        assert all(len(set(cc[i] for i in f))==3 for f in d)
        deg=Counter(e for t in d for e in combinations(t,2))
        assert set(e for e,k in deg.items() if k==1)=={(0,1),(1,2),(2,3),(0,3)} and max(deg.values())==2
        patterns[(sum(0 in t for t in d),sum(2 in t for t in d),new.count(0))]+=1
    return len(colls),patterns

if __name__=='__main__':
    for c in ((0,1,0,2),(0,1,0,1)):
        for k in range(8):
            n,d=check(c,k)
            print(c,k,n,dict(d))
