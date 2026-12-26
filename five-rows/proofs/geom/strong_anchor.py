"""Verify the 7-core 6/8-column projection exclusion using just its supports.
No numeric model or optimization library. Only exact integer arithmetic.
"""
from pathlib import Path
from itertools import combinations as choose
from collections import defaultdict
import gzip,json,sys
import support_lift as geom

home=Path(__file__).resolve().parent

def setup(n):
    geom.configure(n)
    S=geom.getset(home.parents[1]/'certificates'/f'strong_{n}.json')
    assert len(S)==n*n+2*n-8
    assert all(any(f&a for f in S) for a in geom.bits(geom.V))
    K=geom.kclose(S)
    P,H=geom.possible_gale(S)
    Y,bonus=geom.candidates(S,P,K)
    assert not bonus
    O,G=geom.signed_graph(Y,K)
    print('n',n,'S',len(S),'K signs',len(K),'possible',len(P),'forced',len(H),'cells',len(Y),'states',len(O))
    return S,P,H,O,G

def verify8():
    S,P,H,O,G=setup(8)
    d=json.loads(gzip.decompress((home/'strong8_cover.json.gz').read_bytes()))
    assert set(d['S'])==S
    pp=geom.support_options(P,H)
    # A state is relevant if its six-set contains a positive 5-set not in S.
    # Bit j records its relevance in projected table j.
    allowed=defaultdict(int)
    for i,p in enumerate(pp):
        for f in p-S:allowed[f]|=1<<i
    rows=[]
    for y,s in O:
        b=0
        for a in geom.bits(y):b|=allowed[y^a]
        rows.append(b)
    index={y*s:j for j,(y,s) in enumerate(O)}
    groups=[]
    pairs=0;exclusive=0
    for gl in d['groups']:
        g=[index[x] for x in gl]
        assert g and len(set(g))==len(g)
        for i,j in choose(g,2):
            pairs+=1
            if G[i]>>j&1:continue
            assert rows[i]&rows[j]==0
            exclusive+=1
        groups.append(g)
    print('tables',len(pp),'groups',len(groups),'pairs',pairs,'disjoint-profile pairs',exclusive)
    covered=0;full=(1<<len(pp))-1
    for pos,row in enumerate(d['weights'],1):
        m=[0]*len(O);total=0
        for i,w in row:
            assert type(i) is int and 0<=i<len(groups) and type(w) is int and w>0
            total+=w
            for j in groups[i]:m[j]+=w
        assert total>0
        good=full
        for j,t in enumerate(m):
            if 84*t<=total:good&=~rows[j]
        margin=min((84*v-total for j,v in enumerate(m) if good&rows[j]),default=0)
        assert margin>0
        print('cover',pos,'weight',total,'margin',margin,'profiles',good.bit_count(),'new',(good&~covered).bit_count())
        covered|=good
    assert covered==full
    # Positive margins prove that at most 83 states can coexist. Full N is even.
    print('n=8 upper N6',2*((len(S)+83)//2))

def verify6():
    S,P,H,O,G=setup(6)
    stable,calls=geom.max_stable(G)
    assert len(stable)<=37
    print('n=6 compatible states at most',len(stable),'nodes',calls,'upper N6',2*((len(S)+len(stable))//2))

if __name__=='__main__':
    if not __debug__:raise SystemExit('Run without -O')
    verify6()
    verify8()
    print('OK strong support extension')
