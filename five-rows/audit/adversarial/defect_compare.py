"""Compare the two signed pattern enumerations via exact row-group permutations."""
from pathlib import Path
from itertools import permutations, product, combinations
from collections import Counter,defaultdict
from defect_all import validate
HERE=Path(__file__).resolve().parent
def read_ref(path):
    for line in path.read_text().splitlines():
        t=line.split();m=int(t[1]);p=int(t[3]);q=(10-m)//2
        cols=[]
        for c in t[4:]:
            a,b=map(int,c.split(','))
            assert a>=0 and b>=0 and a<1<<m and not b&~a and b%(1<<p)==0
            cols.append(tuple(0 if not a>>j&1 else 1 if j<p or b>>j&1 else 2 for j in range(m)))
        yield q,p,tuple(cols)
def read_alt():
    for q in range(4):
        path=HERE/f'alt-defect{q}.txt'
        if q==0 and not path.exists():
            lines=['0 '+s[9:] for s in (HERE/'defect_independent.log').read_text(encoding="utf-8-sig").splitlines() if s.startswith('solution ')]
        else:lines=path.read_text().splitlines()
        for line in lines:
            x,y,*v=line.split()
            assert int(x)==q
            yield q,int(y),tuple(tuple(map(int,c)) for c in v)
def canonical(n,p,cols):
    sign=[(j>=p,1 if j<p//2 or p<=j<(p+n)//2 else -1) for j in range(n)]
    # Sort row classes by the multisets of coloured column profiles they meet.
    fingerprints=[tuple(sorted((sign[j],u) for j,u in enumerate(col) if u)) for col in cols]
    groups=defaultdict(list)
    for j in range(n):
        k=sign[j],tuple(sorted((col[j],code) for col,code in zip(cols,fingerprints) if col[j]))
        groups[k].append(j)
    # The signature guides a search only. Equality of the resulting full
    # matrices implies a genuine joint label and signed-row permutation.
    keys=sorted(groups)
    return min((tuple(sign[j] for j in order),
                tuple(sorted(tuple(c[j] for j in order) for c in cols)))
        for perm in product(*(permutations(groups[k]) for k in keys))
        for order in [sum(perm,())])
def inspect(rows):
    representatives=defaultdict(set)
    totals=Counter();profiles=Counter()
    for q,p,cols in rows:
        n=10-2*q
        validate(cols,p,n)
        a=[sum(1<<j for j,t in enumerate(c) if t) for c in cols]
        assert len(a)==13
        high=[c for c in a if c.bit_count()>=3]
        z=len(a)-len(high)
        count=Counter(x for x in a if x.bit_count()==3)
        t=sum(v-1 for v in count.values())
        assert z+t<=4*q and not any(x.bit_count()==1 for x in a)
        assert all(x.bit_count()!=2 or c.count(1)==2 for x,c in zip(a,cols))
        if q==1:assert z>=2
        if q==2:
            assert z>=5
            if z==5 and not t:assert sum(not(x&y) for x,y in combinations(high,2))==1
        if q==3:assert 2*z+t>=16
        totals[q,p]+=1
        profiles[q,z,t]+=1
        representatives[q,p].add(canonical(n,p,cols))
    return representatives,totals,profiles

if __name__=='__main__':
    if not __debug__:raise SystemExit('Run with assertions enabled')
    a,aa,aaa=inspect(read_ref(HERE.parents[1]/'search/eight/defect-all.txt'))
    b,bb,bbb=inspect(read_alt())
    for q in range(4):
        for p in range(0,11-2*q,2):
            print('q',q,'p',p,'reference',aa[q,p],'alternate',bb[q,p],'classes',len(a[q,p]),len(b[q,p]),'differences',len(a[q,p]-b[q,p]),len(b[q,p]-a[q,p]))
            assert a[q,p]==b[q,p]
    print('profiles (q,z,t) reference',sorted(aaa.items()))
    print('profiles (q,z,t) alternate',sorted(bbb.items()))
    print('all row/sign/column isomorphism classes coincide')
