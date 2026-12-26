"""Exact signed projection witnesses for the remaining 74-sets. Run in study root.
The unrestricted Gale coordinates of a true game must give a single sign for
each sorted 4-row minor even across different triple projections.
"""
from pathlib import Path
import sys,json,argparse
from collections import defaultdict,deque,Counter
from itertools import combinations as choose
from functools import lru_cache
DIR=Path(__file__).resolve().parent
ROOT=DIR.parents[1]
sys.path.insert(0,str(ROOT/'certificates'))
from strong import minor
FULL=(1<<13)-1
def bits(x):
    while x:yield x&-x;x&=x-1
def label(x):return ''.join(format(y.bit_length()-1,'x') for y in bits(x))
def original():
    A=set()
    for f in choose(range(13),5):
        if len({minor(6,f+(i,)) for i in range(13) if i not in f})==1:
            A.add(sum(1<<j for j in f))
    assert len(A)==90 and sorted(A)==list(map(int,(DIR/'base8.txt').read_text('ascii').split()))
    return frozenset(A)
def identities(F):
    assert len(F)<=90 and all(0<x<=FULL and x.bit_count()==5 for x in F)
    assert all(any(e&f for f in F) for e in bits(FULL))
    counts=Counter(f^b for f in F for b in bits(f));assert set(counts.values())=={2}
def flip(F,W):
    assert 0<W<=FULL and W.bit_count()==6
    faces=frozenset(W^b for b in bits(W))
    old=F&faces;assert 2<=len(old)<=4
    a=sum(W^x for x in old);b=W^a
    assert {s for s in F if s&b==b}==old
    assert not any(s&a==a for s in F)
    T=F^faces
    identities(T)
    return T
def route(start,dest,n):
    @lru_cache(None)
    def search(F,remaining):
        d=(F^dest)
        if not d:return ()
        if len(d)>6*remaining:return None
        if not remaining:return None
        groups=Counter(f|x for f in F for x in bits(FULL^f))
        vals=[]
        for w,count in groups.items():
            if count not in (2,3,4):continue
            move=[w^b for b in bits(w)]
            score=sum(f in d for f in move)
            if len(d)+6-2*score>6*(remaining-1):continue
            x=sum(f^w for f in move if f in F)
            if any(f&x==x for f in F):continue
            vals.append((-score,w))
        for _,w in sorted(vals):
            result=search(flip(F,w),remaining-1)
            if result is not None:return (w,)+result
        return None
    r=search(start,n)
    assert r is not None and len(r)==n
    return list(r)

def balanced(S):
    remaining=set(S);possible={0};components=[]
    while remaining:
        a=remaining.pop();c={a:1};q=[a]
        while q:
            f=q.pop()
            for h in S:
                if (f&h).bit_count()!=4:continue
                if h in c:assert c[h]!=c[f]
                else:c[h]=-c[f];remaining.remove(h);q.append(h)
        n=sum(x>0 for x in c.values())
        components.append((n,len(c)-n));possible={k+j for k in possible for j in components[-1]}
    assert 37 in possible
    return sorted(components)
def cuts(S):
    # Generate both transversals, then orient all sorted minors consistently.
    hit={x for x in range(FULL) if all(x&f for f in S)}
    tab={}
    for t in range(FULL):
        if t.bit_count()!=3:continue
        w=FULL^t
        p=sum(x for x in bits(w) if (t&(x-1)).bit_count()%2)
        tab[t]=[u^p for u in hit if not u&t and w^u in hit]
        assert tab[t]
    assert len(tab)==286
    return tab

def shortest(tab):
    nbr=defaultdict(list)
    for t,arr in tab.items():
        for i,j in choose(bits(FULL^t),2):
            c={(m&(i|j)).bit_count()%2 for m in arr}
            if len(c)==1:
                b=c.pop();nbr[t|i].append((t|j,b));nbr[t|j].append((t|i,b))
    best=None
    for start in sorted(nbr):
        wave=deque([(start,0,(start,))]);seen={(start,0)}
        while wave:
            u,x,p=wave.popleft()
            if best and len(p)>=len(best):break
            for v,w in nbr[u]:
                if v==start and x!=w:best=p;break
                if (v,x^w) not in seen:
                    seen.add((v,x^w));wave.append((v,x^w,p+(v,)))
        if best and len(best)==3:break
    return list(best) if best else None

def prove(S,p):
    # Directly enumerate all 1024 cuts at every edge. Count swaps by
    # greater, not smaller, labels. No reliance on the graph constructor.
    assert len(p)>=3;prod=1;rows=[]
    for a,b in zip(p,p[1:]+p[:1]):
        t=a&b;assert a.bit_count()==b.bit_count()==4 and t.bit_count()==3
        i,j=a^t,b^t;w=FULL^t
        q=w;possible=[]
        while q:
            if all(f&q and f&(w^q) for f in S):
                sign=(-1)**((q&(i|j)).bit_count()+sum(x>i for x in bits(t))+sum(x>j for x in bits(t)))
                possible.append(sign)
            q=(q-1)&w
        assert possible and len(set(possible))==1
        prod*=possible[0];rows.append((label(t),len(possible)//2,possible[0]))
    assert prod==-1
    return rows

def audit(path,make=False):
    data=path.with_suffix('.json')
    certs=[] if make else json.loads(data.read_bytes())
    originalK=original();rows=path.read_text('ascii').splitlines()
    if not make:assert len(rows)==len(certs)
    for j,line in enumerate(rows):
        dist,n,*nums=map(int,line.split());K=frozenset(nums[:n]);S=frozenset(nums[n:])
        assert len(K)==n and len(S)==len(nums)-n==74 and S<=K
        identities(K);comps=balanced(S);tab=cuts(S)
        if make:
            word=route(originalK,K,dist)
            cycle=shortest(tab)
            if cycle is None:raise AssertionError(('no simple signed cycle',j))
            certs.append({'path':word,'cycle':cycle})
        record=certs[j]
        assert len(record['path'])==dist
        T=originalK
        for w in record['path']:T=flip(T,w)
        assert T==K
        res=prove(S,record['cycle'])
        print(j,dist,n,'components',comps,'all 286 cuts possible','negative cycle',
              [label(w) for w in record['cycle']],res,flush=True)
    if make:data.write_text(json.dumps(certs,indent=2)+'\n',encoding='ascii')
    print('OK',len(rows),'74-sets rejected by independent cut consistency checks.')
if __name__=='__main__':
    if not __debug__:raise SystemExit('Assertions required')
    arg=argparse.ArgumentParser()
    arg.add_argument('path',type=Path,nargs='?',default=DIR/'remaining.txt')
    arg.add_argument('--make',action='store_true')
    a=arg.parse_args();audit(a.path,a.make)
