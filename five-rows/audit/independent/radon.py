"""Exact independent-set and Radon obstruction checks for two 11-point 5-polytopes.
All input rows and proposed clique covers come from the historical beta40.py;
they are checked here rather than assumed.  No imports beyond the standard library.
"""
from itertools import combinations as choose
from collections import Counter
import pathlib, json
def source():
    return json.loads(pathlib.Path(__file__).with_name("beta40data.json").read_text())
def bits(i):
    while i:
        f=i&-i
        yield f.bit_length()-1
        i-=f
def asmask(s):return sum(1<<int(c,16) for c in s)
def show(z):return ''.join(format(i,'x') for i in bits(z))
def det(rows):
    a=[list(r) for r in rows]
    n=len(a)
    k=1; sign=1
    for j in range(n-1):
        p=next((x for x in range(j,n) if a[x][j]),None)
        if p is None:return 0
        if p!=j:
            a[p],a[j]=a[j],a[p]
            sign=-sign
        for i in range(j+1,n):
            for h in range(j+1,n):
                q=a[i][h]*a[j][j]-a[i][j]*a[j][h]
                assert q%k==0
                a[i][h]=q//k
        k=a[j][j]
    return sign*a[-1][-1]
def facets(rows):
    assert all(r[0]-r[1]+r[4]>0 for r in rows)
    d={(sum(1<<i for i in f)):det(rows[i] for i in f) for f in choose(range(11),6)}
    assert min(map(abs,d.values()))>0
    F=[]
    for f in range(1<<11):
        if f.bit_count()!=5:continue
        side={bool(d[f|1<<j]>0)^bool((f>>j).bit_count()%2) for j in range(11) if not f>>j&1}
        if len(side)==1:F.append(f)
    return F
def independent(F,cover):
    n=len(F)
    bad=[sum(1<<j for j,y in enumerate(F) if (x&y).bit_count()>=4) for x in F]
    cl=[sum(1<<j for j,x in enumerate(F) if (x&y)==x) for y in cover]
    covers=[sum(1<<k for k,q in enumerate(cl) if q>>j&1) for j in range(n)]
    assert len(cover)==41 and all(y.bit_count()==6 for y in cover)
    assert all(q.bit_count()>=2 for q in covers)
    def recurse(A,B,S):
        k=20-S.bit_count()
        if not k:
            yield S
            return
        if A.bit_count()<k or B.bit_count()<2*k:return
        i=min(bits(B),key=lambda i:(cl[i]&A).bit_count())
        C=cl[i]&A
        for j in bits(C):
            yield from recurse(A&~bad[j],B&~covers[j],S|1<<j)
        if B.bit_count()>2*k:
            yield from recurse(A&~C,B&~(1<<i),S)
    return list(recurse((1<<n)-1,(1<<41)-1,0))
def radon_misses(F):
    U=(1<<11)-1
    # Complementary facets: F cannot avoid P nor Q of the Radon partition.
    hs=bytearray(1<<11)
    for f in F:
        r=U^f; t=r
        while t:
            hs[t]=1
            t=(t-1)&r
    for s in range(U+1):
        if s.bit_count()!=3:continue
        t=U^s
        a=(t-1)&t
        while a:
            if not hs[a] and not hs[t^a]:break
            a=(a-1)&t
        if not a:yield s
def check(case):
    rows,x,y,cov,absent=case
    F=facets(rows);n=len(F)
    assert len(F)==56-2*len(absent)
    sets=independent(F,[asmask(s) for s in cov.split()])
    assert len(sets)==len(set(sets))
    assert all(sum(1<<F.index(asmask(s)) for s in q.split()) in sets for q in [x,y])
    bip=Counter(a|b for a,b in choose(sets,2) if not (a&b))
    examples=[asmask(s) for s in (x+' '+y).split()]
    bc=[show(z) for z in radon_misses(examples)]
    print('K facets',len(F), 'alpha20 sets', len(sets),'pairs',sum(bip.values()),'selections',len(bip))
    print('given witness fails for',len(bc),'triples',*bc)
    counter=Counter(); c0=Counter(); survive=[]
    for m in bip:
        p=[F[i] for i in bits(m)]
        s=list(radon_misses(p))
        if not s:survive.append(p)
        counter[len(s)]+=1
        c0.update(s)
    print('counts sorted by failed triples',sorted(counter.items()))
    print('most effective single triple',[(show(t),count) for t,count in c0.most_common(5)])
    assert not survive
    # A single prescribed triple suffices for every balanced selection.
    forced='013' if n==56 else '016'
    assert len(sets)==(64 if n==56 else 13)
    assert len(bip)==(224 if n==56 else 2) and len(bip)==sum(bip.values())
    assert c0[asmask(forced)]==len(bip)
    print('survive',len(survive),'common obstruction',forced)

if __name__=='__main__':
    if not __debug__:raise SystemExit('Run with assertions enabled')
    for case in source():check(case)
