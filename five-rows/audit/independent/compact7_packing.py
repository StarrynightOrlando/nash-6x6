"""Canonical one-sided obstruction for the compact seven-anchor construction.
Read the fixed rows. Check only the rank-six determinant signs. No solver.
"""
from compact7_audit import KA,determinant
from itertools import combinations as choose
from collections import Counter
import functools

# Strings in the small certificates use a=10.
def labels(text):
    return frozenset(int(c,16) for c in text)

@functools.lru_cache(None)
def sign(J):
    z=determinant([KA[i] for i in J]+list(KA[7:7+6-len(J)]))
    assert z
    return 1 if z>0 else -1

def old_test(A):
    J=frozenset(A)
    out={(-1)**sum(x>i for x in J)*sign(tuple(sorted(J|{i})))*sign(tuple(sorted(J)))
         for i in set(range(7))-J}
    return next(iter(out)) if len(out)==1 else 0

def facet(F,n):
    assert len(F)==5
    e=old_test(frozenset(v for v in F if v<7))
    return e and all((-1)**sum(7<=v<i for v in F)==e for i in range(7,n+5) if i not in F)

def six():
    # A list entry is a six-set. Repeat it with the indicated multiplicity.
    data='''
    012357 3  01237a 1  01267a 1  01269a 2  01278a 1
    013456 3  01346a 3  01379a 2  025678 3  025689 2
    02689a 1  02789a 2  034578 1  03459a 3  035689 1
    035789 2  03789a 1  04569a 3  123456 2  123478 1
    12356a 1  12369a 2  123789 2  12389a 1  12789a 2
    13789a 1  234567 1  234578 2  234589 3  23469a 3
    245678 3  245689 3
    '''.split()
    cover=[labels(s) for s,m in zip(data[::2],data[1::2]) for _ in range(int(m))]
    assert len(cover)==62 and all(len(c)==6 for c in cover)
    K={frozenset(t) for t in choose(range(11),5) if facet(frozenset(t),6)}
    assert len(K)==56 and labels('01256') in K
    left=K-{labels('01256')}
    multiplicity=Counter(sum(f<=g for g in cover) for f in left)
    assert min(multiplicity)>=3
    print('n=6: clique count',len(cover),'coverage histogram excluding 01256',dict(multiplicity))

def families(n):
    z=n+4;p=z-1
    groups=[
      ((0,1,2,7,8,z),(0,1,8)), ((0,1,3,7,p,z),(0,1,p)),
      ((0,1,2,3,5,7),(0,2,3)), ((0,2,5,6,7,8),(2,5,8)),
      ((0,1,3,4,5,6),(0,3,6)), ((0,1,3,4,6,z),(0,3,6)),
      ((0,3,4,5,p,z),(0,4,p)), ((0,4,5,6,p,z),(0,4,p)),
      ((2,3,4,5,7,8),(2,5,8)), ((2,3,4,6,p,z),(3,6,p)),
      ((2,4,5,6,7,8),(2,5,8)), ((0,3,5,7,8,9),(5,7,9)),
      ((1,2,3,7,8,9),(2,7,9))]
    for x in (0,1):
        groups.append(((x,2,z-3,z-2,p,z),(2,z-3,p)))
        for j in range(7,z-4,2):
            groups.append(((x,j,j+1,j+2,j+3,j+4),(j,j+2,j+4)))
    return groups

def many(n):
    assert n>=8 and n%2==0
    used=set()
    groups=families(n)
    for group,omits in groups:
        G=frozenset(group)
        assert len(G)==6 and len(set(omits))==3 and set(omits)<=G
        for i in omits:
            A=G-{i}
            assert A not in used
            assert facet(A,n)
            used.add(A)
    assert len(groups)==n+9 and len(used)==3*(n+9)
    print('n',n,'cliques',len(groups),'disjoint facets',len(used))
if __name__=='__main__':
    if not __debug__:raise SystemExit('Run with assertions enabled')
    six()
    assert old_test({0})==old_test({1})==1
    # 8 and 10 cover every exceptional label order; later instances are controls.
    for n in (8,10,12,14,16,24,80):many(n)
