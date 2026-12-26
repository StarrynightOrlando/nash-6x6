"""Finite local implication and size checks for the adversarial review.
No input data, heavy catalogue enumeration, network, or solver."""
from itertools import product,combinations
from math import comb
from fractions import Fraction as Q
from collections import Counter

def three_terms():
    completions=[]
    def gp(t):return t[0]*t[5]-t[1]*t[4]+t[2]*t[3]
    for full in product((-1,1),repeat=6):
        if abs(gp(full))==1:completions.append(full)
    forced=failed=0
    for p in product((-1,0,1),repeat=6):
        viable=[t for t in completions if all(not x or x==y for x,y in zip(p,t))]
        s=gp(p)
        if abs(s)==3:
            assert not viable
            failed+=1
        if abs(s)==2:
            for j in range(6):
                if p[j] or not p[5-j]:continue
                q=(1 if j in (1,4) else -1)*(s//2)*p[5-j]
                assert viable and all(y[j]==q for y in viable)
                forced+=1
    print('GP partial sign tuples',3**6,'forced single factors',forced,'contradictions',failed)

def envelopes():
    choices=[i for i in range(1<<6) if i.bit_count() in (0,2)]
    ct=0
    for a in product((0,1,2),repeat=6):
        possible=sum(1<<i for i,x in enumerate(a) if x)
        required=sum(1<<i for i,x in enumerate(a) if x==2)
        n=possible.bit_count();b=required.bit_count()
        completions=[t for t in choices if t&possible==t and t&required==required]
        assert bool(completions)==(b<=2 and (b!=1 or n>=2))
        if not completions:continue
        forced_in=possible if n==2 and b==1 else required
        keep=required if b==2 or n==1 else possible
        assert all(t&forced_in==forced_in and t&keep==t for t in completions)
        ct+=1
    print('six-label envelope patterns',3**6,'consistent',ct)

def conflict():
    all_labels=127
    tested=0
    # In a seven-point Radon relation, D is the set of omitted labels
    # of a proposed 6-simplex. Its own sign can determine one missing sign
    # only if D has exactly one member.
    for tup in product((-1,0,1),repeat=7):
        pos=sum(1<<j for j,v in enumerate(tup) if v==1)
        neg=sum(1<<j for j,v in enumerate(tup) if v==-1)
        unknown=all_labels^(pos|neg)
        for D in range(1,128):
            if D&(D-1):
                # Any unknown coefficient among the omitted labels prevents
                # both assertions. Otherwise all omitted signs must agree.
                cc_a=not D&(pos|unknown);cc_b=not D&(neg|unknown)
                direct_a=(D&neg)==D;direct_b=(D&pos)==D
                assert (cc_a,cc_b)==(direct_a,direct_b)
                tested+=1
            else:
                j=D.bit_length()-1
                for state in (-1,1):
                    coef=(-1)**j*state
                    if tup[j] and tup[j]!=coef:continue
                    a=not D&(pos|unknown) or (bool(D&unknown) and coef<0)
                    b=not D&(neg|unknown) or (bool(D&unknown) and coef>0)
                    assert (a,b)==(coef<0,coef>0)
                    tested+=1
    print('Radon seven-set state tests',tested)

def edge_sign():
    tests=0
    for d in (4,5,6):
        for j in range(d):
            for r in range(d):
                if j==r:continue
                projection=(j-(j>r))+(r-(j<r))
                assert projection==j+r-1
                assert (-1)**(projection+r+j)==-1
                tests+=1
    print('link sign comparisons',tests)
    ids=[((1<<42)-1)^(1<<i)^(1<<j) for i in range(21) for j in range(21,42)]
    assert len(set(ids))==441
    assert {sum(t>>j&1 for t in ids) for j in range(42)}=={420}
    print('disjoint color deletions',len(ids),'minimum per-point occurrence',420)

def sizes():
    caps=[]
    for q in range(9):caps.append((280+2*q)//11-14)
    assert caps==[11,11,11,12,12,12,12,12,12]
    assert comb(10,5)<=256 and comb(11,5)<=512
    assert comb(10,5)-26<240
    assert 42*5//3<96 and 56*6//3<160
    assert comb(11,8)*comb(8,4)==11550
    assert comb(11,6)*comb(6,2)==6930
    assert comb(10,5)*5==1260
    assert comb(11,7)==330 and 2*comb(11,6)==924
    assert 42*400061 < 2**32
    # Every active shell prefix respects these equations regardless of the ordering.
    states=0
    for d1,d2,d3 in product(range(12),repeat=3):
        length=1+d1+d2+d3
        v=5+d1
        if length>12 or v>10:continue
        cut=5+3*d1+d2-d3
        assert 2*d3==length+2*v-6-cut
        for parent_missing in range(9):
            q=parent_missing+10-v+d3
            if q>8:continue
            cnt=42-2*parent_missing-length+cut
            assert cnt==56-2*q and cnt<=56
            states+=1
    print('11-label shell caps',caps,'feasible size tuples checked',states)
    # Weighted independence-polynomial consequences, no floating point.
    # B = (2(1+z)^5-1)^(56/10)/z^k at z=5/2, compare its fifth power.
    for k in (20,21):
        a=Q(16791,16)**28*Q(2,5)**(5*k)
        assert a<(1<<30)**5
    assert 31**35<(1<<30)**8
    print('stable arrays: k=20,21 and local rank-three tests below 2^30')
    # Difference in balanced six-polytope estimate at m=12+h.
    assert Q(2,27)*12**2-Q(7,6)*12+Q(13,3)==1
    assert Q(4,27)*12-Q(7,6)==Q(11,18)
    assert 13**2-10*13-25==14
    print('balanced gap polynomials checked')
if __name__=='__main__':
    if not __debug__:raise SystemExit('Run with assertions enabled')
    three_terms();envelopes();conflict();edge_sign();sizes()
