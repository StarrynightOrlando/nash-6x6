"""Integer check of the uniform radius for both arc substitutions. Python >= 3.9."""
from itertools import combinations as choose, permutations
from math import comb, prod
from functools import lru_cache
from blocks import K,G,fixed,flag
@lru_cache(None)
def determinant(rows):
    if not rows:return 1
    # expand using the last column
    j=len(rows)-1
    return sum((-1)**(j+i)*row[j]*determinant(tuple(x[:j] for x in rows[:i]+rows[i+1:]))
               for i,row in enumerate(rows) if row[j])
def terms(d,old):
    r=d-len(old)
    tab=K if d==6 else G
    deg=r*(d-r)
    vals=[0]*(deg+1)
    for indices in choose(range(d),r):
        mat=tuple(tab[i] for i in old)+tuple(tab[11+j] for j in indices)
        D=abs(determinant(mat))
        h=sum(indices)-r*(r-1)//2
        # Each simplex row of divided differences makes a choice k>=i.
        # This upper bound allows terms to cancel only in the leading constant.
        vals[h]+=D*sum(prod(comb(k,i) for i,k in enumerate(p)) for p in permutations(indices))
    assert vals[0]>0
    return vals
def allcoeff(d):
    return [terms(d,s) for r in range(d+1) for s in choose(fixed,d-r)]
def check(v,q):
    # Bound on the error at |x| <= 1/q compared to constant coefficient.
    a=v[0]
    for b in v[1:]:a=a*q-b
    return a
def verify(q=2048):
    assert q>0
    for d in (6,4):
        coeff=allcoeff(d)
        print(d,len(coeff),'min constant',min(a[0] for a in coeff))
        def good(k):return all(check(a,k)>0 for a in coeff)
        l=0;h=1
        while not good(h):h*=2
        while h-l>1:
            m=(l+h)//2
            if good(m):h=m
            else:l=m
        print('sufficient denominator',h,'proof value',q,'success',good(q))
        assert good(q)
if __name__=='__main__':
    if not __debug__:raise SystemExit('Run without -O')
    verify()
