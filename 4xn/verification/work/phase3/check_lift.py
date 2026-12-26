"""Exact four-row obstruction. Standard-library only.
Vertex 6 has swap partner 7, so the same display holds for all m>=8.
"""
from itertools import permutations,combinations
from math import gcd,prod
def determinant(A):
    n=len(A)
    return sum((-1)**sum(p[i]>p[j] for i,j in combinations(range(n),2))*prod(A[k][p[k]] for k in range(n))for p in permutations(range(n)))
def run():
    G=[[(-1)**s*z for z in (1,s,s*s)] for i in range(8)for s in (i^1,)]
    C=[]
    for f in [(0,1,2,3),(0,1,5,6),(1,2,5,6),(2,3,5,6)]:
        assert f[0]+1==f[1] and f[2]+1==f[3]
        # No other label is strictly between the ends of either pair.
        assert all(prod(x-i for i in f)>0 for x in range(8) if x not in f)
        c=[0]*7
        for j,v in enumerate(f):
            c[v]=(-1)**j*determinant([G[i]for i in f if i!=v])
        c=[u//gcd(*c) for u in c]
        assert abs(sum((u>0)-(u<0)for u in c))==4
        assert not any(sum(G[i][k]*x for i,x in enumerate(c))for k in range(3))
        C.append(c)
    assert all(sum(w*z for w,z in zip((14,3,13,7),t))==0 for t in zip(*C))
    print(*C,sep='\n')
    print('positive row dependence verified')
if __name__=='__main__':run()
