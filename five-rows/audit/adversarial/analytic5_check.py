"""Independent short checks of the local counting steps in the article.
No source imports, simplex catalogue, external input or numerical solver.
"""
from itertools import combinations as choose,product
from collections import Counter
from functools import lru_cache

def dual_masks(Q):
    for k in (1,2):
        for x in choose(sorted(Q),k):yield frozenset(x)

def partners(H,B,i):
    # B is the minority of a 4+1 or 3+2 split.
    if i not in H or B=={i}:return frozenset()
    if len(B)==1:return H-B-{i}
    return H-(B if i in B else {i})

def repeat_patterns():
    good=[]
    for h in range(1,4):
        for u,v,w in choose_with_repetition():
            if any(not 4<=x+y-h<=5 for x,y in ((u,v),(u,w),(v,w))):continue
            if min(u,v,w)<h:continue
            if h==2 and u==v==w==3:
                assert all((2*(a+b+c))%4 for a,b,c in product((-1,1),repeat=3))
                continue
            good.append((h,u,v,w))
    assert good==[(1,2,3,3),(1,3,3,3),(2,3,3,4),(3,3,4,4),(3,4,4,4)]
    print('intersection profiles after mixed-neighbour tests',good)

def choose_with_repetition():
    for a in range(1,5):
        for b in range(a,5):
            for c in range(b,5):yield a,b,c

def local4():
    # Keep one representative for outside labels on P.  At the next step
    # a four-set differs from its forced partner set by at most one label.
    a,b,c,r,s,u,v=range(7)
    F=frozenset((a,b,c,r,s))
    P=frozenset((a,b,r,u,v))
    B=frozenset((r,s))
    pool=frozenset(range(10))
    @lru_cache(None)
    def possibilities(i,A):
        ret=[]
        if len(A) not in (3,4):return ret
        for extra in choose(sorted(pool-A-{i}),4-len(A)):
            H=A|set(extra)|{i}
            for C in dual_masks(H):
                if partners(H,C,i)==A:ret.append((H,C))
        return ret
    steps=Counter()
    for minority in dual_masks(P):
        if not all(j in partners(P,minority,i) for i,j in [(a,b),(a,r),(b,r)]):continue
        want={i:partners(F,B,i)^partners(P,minority,i) for i in (a,b,r)}
        if not all(len(q) in (3,4) for q in want.values()):continue
        steps['P']+=1
        for (X,Y),(H,J) in product(possibilities(a,want[a]),possibilities(b,want[b])):
            if X==H or b in partners(X,Y,a) or a in partners(H,J,b):continue
            rs0=partners(F,B,s)
            rs1=partners(X,Y,s);rs2=partners(H,J,s)
            if not rs1 or not rs2 or rs0^rs1^rs2:continue
            if c in rs1:continue # exchange a and b if necessary
            steps['Q']+=1
            assert X=={a,c,s,u,v} and H=={b,c,s,u,v}
            assert Y=={c,s} and r not in X|H and want[r]=={c,u,v}
            for R,D in possibilities(r,want[r]):
                if R in (F,P,X,H):continue
                assert all(all(partners(M,C,i) for M,C in ((P,minority),(X,Y),(H,J),(R,D))) for i in (u,v))
                steps['R']+=1
    assert min(steps.values())>0 and len(steps)==3
    print('four ordinary-label branches',dict(steps))

def equality():
    # In a six-row heavy component classify all choices of six distinct
    # incidence triples of ordinary labels. Row labels 0,1 use one heavy
    # pair, 2,3 the next and 4,5 the last.
    labels=tuple(map(frozenset,choose(range(6),3)))
    steps=Counter()
    for T in choose(labels,6):
        rows=[{i for i,t in enumerate(T) if j in t} for j in range(6)]
        if any(len(x)!=3 for x in rows):continue
        steps['balanced']+=1
        singleton=[[(i,j) for i,j in choose(sorted(x),2) if len(T[i]&T[j])==1] for x in rows]
        if max(map(len,singleton))>1:continue
        steps['one minority pair']+=1
        assert all(len(s)==1 for s in singleton)
        counts=Counter(x for row in singleton for x in row[0])
        assert all(counts[i]==2 for i in range(6))
        if any({v//2 for v in x}!=set(range(3)) for x in T):continue
        steps['transversals']+=1
        # The two unchosen words must be bitwise complements.
        excluded=set(product((0,1),repeat=3))-{tuple(v%2 for v in sorted(x)) for x in T}
        assert len(excluded)==2
        q,h=excluded
        assert all(x!=y for x,y in zip(q,h))
        # Test all assignments of the six row signs.
        for sig in product((-1,1),repeat=6):
            if all(sum(sig[j] for j in range(6) if i in singleton[j][0])==0 for i in range(6)):
                raise AssertionError(('unexcluded six-row pattern',T,sig))
    assert steps['transversals']==4
    print('equality incidence patterns',dict(steps),'consistent signs 0')

def arithmetic():
    # Twice the slack in the displayed bound is a sum of nonnegative terms.
    for q in range(101):
        for b in range(min(4*q,2*q+2)+1):
            assert 2*q-b>=-2
            assert 12*q-5*b>=-8
    for v in range(32):
        for a in range(11):
            if a==0 and v<3:continue
            B=(a==1 and v<=2)
            L=(a==0 and v==3)
            assert v+2*a+2*B>=4-L
            if v+2*a+2*B==4-L:assert v in (0,3,4)
            # v here denotes raw incidence for the one-sided check.
            if not L:
                m=v if a else v-3
                assert 2*(v+m)<=5*(2*v+3*a+3*B-6)
    print('cost inequalities checked')
if __name__=='__main__':
    if not __debug__:raise SystemExit('Run with assertions enabled')
    repeat_patterns();local4();equality();arithmetic()
