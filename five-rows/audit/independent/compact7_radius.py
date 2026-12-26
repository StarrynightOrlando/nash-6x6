"""Integer transformed-arc check.  No imports from the construction under test."""
from compact7_audit import KA,GA,check_source
from itertools import combinations as choose
from math import comb
from functools import lru_cache

def det(M):
    # Fraction-free elimination with exact divisions.
    w=[list(a) for a in M]
    n=len(M)
    z=1
    old=1
    for j in range(n-1):
        p=next((k for k in range(j,n) if w[k][j]),None)
        if p is None:return 0
        if p!=j:
            w[j],w[p]=w[p],w[j];z=-z
        for i in range(j+1,n):
            for k in range(j+1,n):
                q,r=divmod(w[j][j]*w[i][k]-w[i][j]*w[j][k],old)
                assert r==0
                w[i][k]=q
        old=w[j][j]
    return z*w[-1][-1]

def arc(T,q):
    d=len(T[0])
    return tuple(tuple(sum(comb(d-1-j,k-j)*q**(d-1-j)*T[7+j][i] for j in range(k+1))
                       for i in range(d)) for k in range(d))
def adequate(T,q,verbose=False):
    d=len(T[0]);y=arc(T,q)
    total=0;bad=0;counts=[]
    for r in range(d+1):
        neg=pos=0
        for old in choose(T[:7],d-r):
            ref=det(old+T[7:7+r])
            assert ref
            for tail in choose(y,r):
                z=det(old+tail)
                if z*ref<=0:
                    if not verbose:return False
                    bad+=1
                neg+=int(z<0);pos+=int(z>0)
                total+=1
        counts.append([neg,pos])
    if verbose:
        print("rank",d,"q",q,"tested",total,"failed",bad,"negative/positive by block size",counts)
    assert total==comb(7+d,d)
    return bad==0
if __name__=="__main__":
    if not __debug__:raise SystemExit("Run with assertions enabled")
    check_source()
    for c in (KA,GA):
        assert adequate(c,512,True)
        a,b=1,512
        while not adequate(c,b):a,b=b,b*2
        while a+1<b:
            h=(a+b)//2
            if adequate(c,h):b=h
            else:a=h
        assert adequate(c,b,True)
