"""Finite local stress tests for the article, the article and the article.
No external imports or solver. These tests are not needed by the proofs.
"""
from itertools import combinations,product
from collections import Counter
from functools import reduce
from operator import xor
from dataclasses import dataclass


@dataclass(frozen=True)
class Row:
    e: int
    maj: frozenset
    small: frozenset

    @property
    def all(self):
        return self.maj | self.small

    def partners(self,z):
        if z not in self.all:
            return frozenset()
        return self.maj if z in self.small else self.all-{z}

    def pair(self,z,y):
        if y not in self.partners(z):
            return 0
        return self.e*(-1 if self.small and z in self.maj and y in self.maj else 1)

    def remaining(self,four):
        tail=self.all-four
        if not tail:return -self.e
        assert len(tail)==1
        return self.e if tail<=self.maj else -self.e


def row(e,m,d=()):
    assert (len(set(m)),len(set(d))) in [(4,0),(3,2)] and not set(m)&set(d)
    return Row(e,frozenset(m),frozenset(d))


def incidence(rows,z):
    return tuple(r for r in rows if z in r.all)


def residual(rows,z):
    return reduce(xor,(r.partners(z) for r in rows),frozenset())


def valid(rows):
    for f,g in combinations(rows,2):
        cross=f.all&g.all
        if len(cross)>4:return False
        if len(cross)==4 and f.remaining(cross)==g.remaining(cross):return False
    return not any(len(f.all&g.all&h.all)>=4 for f,g,h in combinations(rows,3))


def signed(rows,z):
    return (not sum(r.e for r in rows if len(r.partners(z))==3)
       and all(not sum(r.pair(z,y) for r in rows)
               for y in set().union(*(r.all for r in rows))))


def complete(rows,z):
    """Every possible last effective row incident to z, up to fresh labels."""
    p=residual(rows,z)
    labels=set().union(*(r.all for r in rows))
    for e in (1,-1):
        if len(p)==4:
            for extra in combinations(p,2):
                out=rows+(row(e,{z,*extra},p-set(extra)),)
                if signed(out,z) and valid(out):yield out
        elif len(p)==3:
            out=rows+(row(e,p|{z}),)
            if signed(out,z) and valid(out):yield out
            for y in (labels|{max(labels)+1})-p-{z}:
                out=rows+(row(e,p,{z,y}),)
                if signed(out,z) and valid(out):yield out


def ordinary(rows,chosen):
    """Extend every light label already present on at least two rows.
    Singly present labels remain unrestricted, a deliberate relaxation.
    """
    seen=set()
    todo=[]
    for z in chosen:
        hit=incidence(rows,z)
        if len(hit)>3:return
        if len(hit)==3:
            if not signed(rows,z) or hit in seen:return
            seen.add(hit)
        elif len(hit)==2:todo.append(z)
    if not todo:
        yield rows
    else:
        for more in complete(rows,min(todo)):yield from ordinary(more,chosen)


def ternary():
    # i,x,a,b,c,d correspond to 0,...,5. Unlisted 41 minorities
    # impose no extra coincidences. All choices for 32 co-minorities.
    for v,w in product((None,4,5,6),(None,2,3,6,7)):
        if w==7 and v!=6:continue
        A=row(1,(0,1,2,3)) if v is None else row(1,(1,2,3),(0,v))
        B=row(-1,(0,1,4,5)) if w is None else row(-1,(1,4,5),(0,w))
        C=row(1,(0,2,3),(4,5))
        if valid((A,B,C)):yield A,B,C


def nonslack_impossible(rows,z,known):
    # At least three recorded appearances. A label charging a row is
    # nonordinary. It could have s=0 only at weight four, or in a pair
    # of equal three-support labels outside the assumed ordinary set.
    hit=incidence(rows,z)
    assert len(hit)>=3 and z not in known
    if len(hit)>4:return True
    if len(hit)==4:return not signed(rows,z)
    if any(complete(rows,z)):return False
    if not signed(rows,z):return True
    if any(incidence(rows,t)==hit for t in known):return True
    return not any(incidence(rows,t)==hit for t in set.intersection(*(set(r.all) for r in hit))-{z})


def test_N():
    cases=Counter()
    for A,B,C in ternary():
        assert signed((A,B,C),0)
        for which,F in enumerate((A,B,C)):
            for k in range(1,len(F.all)):
                for co in combinations(F.all-{0},k):
                    chosen={0,*co}
                    for rows in ordinary((A,B,C),chosen):
                        cases[which,bool(F.small),len(chosen)]+=1
                        assert len(chosen)<=3
                        if not F.small:continue
                        main=F.maj&chosen
                        if len(chosen)==3:
                            assert len(main)>=2
                            assert any(not r.small and r.e==F.e and main<=r.all for r in rows)
                            for t in F.all-chosen:
                                assert nonslack_impossible(rows,t,chosen)
                        if not which:
                            assert len(chosen)==2 and not chosen & {2,3}
                        if which==1 and len(chosen)==2 and main:
                            x=next(iter(main))
                            if x==1 and A.small:
                                for t in (4,5):
                                    assert len(residual(rows,t))==2
                            elif x==1:
                                a=next(iter(F.small-{0}))
                                assert a in (2,3) and nonslack_impossible(rows,a,chosen)
                            else:
                                a=next(iter(F.small-{0}))
                                assert x in (4,5) and a in (2,3)
                                assert nonslack_impossible(rows,a,chosen)
                                assert nonslack_impossible(rows,1,chosen)
    print('ordinary N local completions',dict(sorted(cases.items())))


def test_MM():
    i,j,x,a,b,c,d=range(7)
    for lo in (False,True):
        if lo:
            F=row(1,(i,j,a),(x,b))
            G=row(-1,(i,j,c),(x,d))
        else:
            F=row(1,(i,j,x),(a,b))
            G=row(-1,(i,j,x),(c,d))
        hit=0
        for rows in ordinary((F,G),{i,j}):
            assert len(rows)==4
            assert len(residual(rows,b))==len(residual(rows,d))==2
            hit+=1
        assert hit==2
        print('M-M common low',lo,'orientations',hit)


def test_BB():
    # Signs F-, A_i+, A_j+, C_i+, C_j+. Distinct major companions x,y.
    # Attempt to complete x,y at 4 and h at 5 in all partial records.
    i,j,x,y,h,a,b=range(7)
    F=row(-1,(x,y,h),(i,j))
    Ci=row(1,(i,a,b),(y,h))
    counts=Counter()
    # Up to relabeling, a,b and c,d share zero, one or two points.
    for c,d in ((7,8),(a,7),(a,b)):
        Cj=row(1,(j,c,d),(x,h))
        # Co-minorities in A_i,A_j cannot be x,y,h, by the degree
        # assumptions. Allow every old and fresh choice otherwise.
        old={i,j,a,b,c,d}
        for r in old-{i,a,b}|{9}:
            Ai=row(1,(x,a,b),(i,r))
            for s in (old|{r,10})-{j,c,d}:
                Aj=row(1,(y,c,d),(j,s))
                rows=(F,Ci,Cj,Ai,Aj)
                if not valid(rows) or not signed(rows,i) or not signed(rows,j):continue
                counts['base']+=1
                for out in complete(rows,x):
                    if not signed(out,y) or len(incidence(out,y))!=4:continue
                    counts['last_xy']+=1
                    assert len(incidence(out,h))==4
                    assert len(residual(out,h))==1
                    assert not any(complete(out,h))
    print('B-B hard branch',dict(counts),'survivors 0')


def test_obstruction():
    i,j,p,P,q,Q,r,R=range(8)
    rows=tuple(f for t,e in ((i,1),(j,-1)) for f in
        (row(e,(t,p,q),(P,Q)),row(e,(t,P,r),(p,R)),row(e,(t,Q,R),(q,r))))
    assert valid(rows) and all(signed(rows,t) for t in range(8))
    cols={tuple(len(f.partners(t)) for f in rows) for t in range(8)}
    assert len(cols)==8
    print('six-row incidence obstruction valid',sorted(cols))


if __name__=='__main__':
    if not __debug__:raise SystemExit('Run with assertions enabled')
    test_N()
    test_MM()
    test_BB()
    test_obstruction()
