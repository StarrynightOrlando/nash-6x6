"""Integer conflict covers for six-row extensions of the signed-height family.
The large case only assumes that {0,1,4} is missing on the complementary side.
The data needed for --verify are generated from scratch by the same run.
"""
from pathlib import Path
from itertools import combinations as choose
from collections import defaultdict
from functools import lru_cache
import sys
import json
from math import comb
import anti
from anti_second import det,K

TAG={0,1,4}
certfile=Path(__file__).with_name('SpectrumLift.json')


@lru_cache(None)
def flag(A):
    x=det([K[i][:len(A)] for i in A])
    assert x
    return 1 if x>0 else -1


def support(f,v):
    return len({(-1)**sum(i>j for i in f)*flag(tuple(sorted(i for i in f+(j,) if i<7)))
                for j in v if j not in f})==1


def positive(f):
    H=tuple(i for i in f if i<7)
    if not H:return False
    b=tuple(anti.pm(i-7) for i in sorted((j for j in f if j>=7),key=lambda j:(j-7)^1))
    value=anti.pos(H,b)
    if value:assert TAG.intersection(H)
    return value


def short_groups(t):
    v=range(7+2*t)
    P={f for f in choose(v,5) if positive(f)}
    S={f for f in P if support(f,v)}
    n=2*t+2
    assert len(S)==n*n+2*n-8
    groups=defaultdict(set)
    for f in P-S:
        for i in v:
            if i in f:continue
            y=tuple(sorted(f+(i,)))
            if y[4]<7:
                groups[-1].add(y[:5]+(min(y[5],7),))
            else:
                groups[y[4]-7].add(y[:4])
    return groups


def family():
    for k,m in ((6,8),(4,7),(4,8)):
        yield 'large.%d.%d'%(k,m),sorted(f for f in choose(range(m),k) if TAG.intersection(f))
    for t in (2,3,4):
        h=short_groups(t)
        for i in range(-1,2*t-1):yield 't%d.%d'%(t,i),sorted(h[i])


def lowbits(s):
    while s:
        b=s&-s
        yield b.bit_length()-1
        s^=b


def graph(A):
    k=len(A[0])
    faces=defaultdict(int)
    for i,f in enumerate(A):
        m=sum(1<<j for j in f)
        w=m
        while w:
            faces[w]|=1<<i
            w=(w-1)&m
    out=[0]*len(A)
    for W in choose(sorted(set().union(*A)),k+1):
        p,q=0,0
        for j,i in enumerate(W):
            H=tuple(x for x in W if x!=i and x<7)
            if anti.pm(j)*flag(H)>0:p|=1<<i
            else:q|=1<<i
        assert p and q
        a,b=faces[p],faces[q]
        if a and b:
            for i in lowbits(a):out[i]|=b
            for i in lowbits(b):out[i]|=a
    return out


def color(g):
    n=len(g);mask=(1<<n)-1
    comp=[mask^(1<<i)^h for i,h in enumerate(g)]
    used=[0]*n
    subsets=[]
    pending=set(range(n))
    while pending:
        i=max(pending,key=lambda h:(used[h].bit_count(),comp[h].bit_count(),-h))
        c=0
        while used[i]>>c&1:c+=1
        if c==len(subsets):subsets.append([])
        subsets[c].append(i);pending.remove(i)
        for j in pending:
            if comp[i]>>j&1:used[j]|=1<<c
    return subsets


def conflicting(a,b):
    # Independent pairwise check, trying all circuits in the union.
    d=len(a)
    for W in choose(sorted(set(a)|set(b)),d+1):
        plus=[];minus=[]
        for i,x in enumerate(W):
            H=tuple(y for y in W[:i]+W[i+1:] if y<7)
            (plus if (-1)**i*flag(H)>0 else minus).append(x)
        if not plus or not minus:continue
        if (all(x in a for x in plus) and all(y in b for y in minus)) or (
            all(x in b for x in plus) and all(y in a for y in minus)):return True
    return False


def verify(generate=False):
    data={} if generate else json.loads(certfile.read_text())
    out={};cnt=0
    for name,F in family():
        if generate:data[name]=color(graph(F))
        parts=data[name]
        assert sorted(i for cluster in parts for i in cluster)==list(range(len(F)))
        for cluster in parts:
            for i,j in choose(cluster,2):
                assert conflicting(F[i],F[j]),(name,F[i],F[j])
                cnt+=1
        out[name]=len(parts)
        if name.startswith('large'):
            print(name,len(F),'items',len(parts),'cliques')
    if generate:certfile.write_text(json.dumps(data,separators=(',',':'))+'\n')
    assert set(out)==set(data)
    assert [out[k] for k in ('large.6.8','large.4.7','large.4.8')]==[10,9,13]
    order=[0,5,4,6,7,3,2,1]
    for i,j in choose(order,2):
        H=tuple(x for x in sorted((i,j)) if x<7)
        assert flag(H)*(-1 if i>j else 1)==-1
    for t in (2,3,4):
        n=2*t+2
        scores=[out['t%d.%d'%(t,i)] for i in range(-1,2*t-1)]
        cap=n*n+2*n-8+sum(scores)
        print('n',n,'cliques',scores,'N6 <=',cap,'target',(n+6)*(n*n+2)//6)
        assert cap<(n+6)*(n*n+2)//6
    print('pairwise Radon witnesses checked',cnt)
    for n in range(12,30,2):
        r=n-2
        assert (n+1)*(n+2)+10+9+13*(r-2)+4*comb(r-2,2)==3*n*n-2*n+9
    print('all checks passed')


if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    verify('--generate' in sys.argv)
