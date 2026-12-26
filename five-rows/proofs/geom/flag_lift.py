"""Fixed-size certificate generator/checker for projections of two-flag type.
Run: py flag_lift.py. Only Python standard library and ../../certificates/blocks.py.
"""
from pathlib import Path
from itertools import combinations as choose, product
from math import comb
from functools import lru_cache
import sys
import json

home=Path(__file__).resolve().parent
sys.path.insert(0,str(home.parents[1]/'certificates'))
import blocks

OLD=tuple(range(11))
EXTRA=11
ALPHABET='0123456789ab'

def patterns(q):
    """Keep only occupied consecutive pairs and remove the empty pairs."""
    for k in range((q+1)//2,q+1):
        for st in product((1,2,3),repeat=k):
            if k+st.count(3)!=q:continue
            yield tuple(11+2*i+j for i,m in enumerate(st) for j in (0,1) if m&(1<<j))

@lru_cache(None)
def possible(y):
    return any(blocks.positive(f) for f in choose(y,5))

@lru_cache(None)
def reduced(k,p):
    """p=-1 restricts to q=0. p=None is unrestricted. Otherwise p is a parity."""
    V=set()
    for delta in (0,1):
        q=2*k+delta
        if q>6 or (p==-1 and q):continue
        for arc in patterns(q):
            if k and p in (0,1) and (arc[delta]-11)%2!=p:continue
            for old in choose(OLD,6-q):
                if possible(old+arc):
                    V.add(old+((EXTRA,) if delta else ()))
    return sorted(V)

@lru_cache(None)
def forbidden(k):
    """Signs of a (7-2k)-term affine dependence after appending the k pairs."""
    bad=[]
    for z in choose(OLD+(EXTRA,),7-2*k):
        s=set()
        for j,i in enumerate(z):
            rest=tuple(x for x in z if x!=i and x!=EXTRA)
            if (-1)**j*blocks.flag(6,rest)>0:s.add(i)
        assert s and s!=set(z)
        bad.append((s,set(z)-s))
    return bad

def conflicts(k,items):
    adj=[0 for x in items]
    sets=list(map(set,items))
    for a,b in forbidden(k):
        left=[i for i,y in enumerate(sets) if a<=y]
        right=[i for i,y in enumerate(sets) if b<=y]
        l=sum(1<<i for i in left)
        r=sum(1<<i for i in right)
        assert l&r==0
        for i in left:adj[i]|=r
        for i in right:adj[i]|=l
    return adj

def cover(g):
    """Greedily color the complement. Only the verified cover is used."""
    n=len(g);full=(1<<n)-1
    comp=[full^(1<<i)^h for i,h in enumerate(g)]
    used=[0]*n
    parts=[]
    pool=set(range(n))
    while pool:
        i=max(pool,key=lambda h:(used[h].bit_count(),comp[h].bit_count(),-h))
        c=0
        while used[i]>>c&1:c+=1
        if c==len(parts):parts.append([])
        parts[c].append(i);pool.remove(i)
        for j in pool:
            if comp[i]>>j&1:used[j]|=1<<c
    return parts

def code(t):
    return ''.join(ALPHABET[i] for i in t)

Cases=(('old',0,-1),('0',0,None),('1-even',1,0),('1-odd',1,1),
       ('2-even',2,0),('2-odd',2,1))

def generate():
    data={}
    for name,k,p in Cases:
        items=reduced(k,p)
        g=conflicts(k,items)
        q=cover(g)
        print(name,len(items),len(q))
        data[name]=[[code(items[i]) for i in row] for row in q]
    return data

def verify(data):
    limits={'old':32,'0':50,'1-even':26,'1-odd':26,'2-even':11,'2-odd':7}
    for name,k,p in Cases:
        items=reduced(k,p)
        g=conflicts(k,items)
        idx={code(t):i for i,t in enumerate(items)}
        covered=set()
        for row in data[name]:
            assert row and len(set(row))==len(row)
            assert all((g[idx[x]]>>idx[y])&1 for x,y in choose(row,2))
            covered.update(row)
        assert covered==set(idx)
        assert len(data[name])<=limits[name]
        print(name,len(items),'candidates',len(data[name]),'cliques')
    # For t>=2 the slack is cubic at most. Check four points exactly.
    for t in range(8):
        n=6+2*t
        if t==0:outside=32
        elif t==1:outside=50+26
        else:
            outside=50+26*(2*t-1)+11*(t-1)**2+7*(t-2)*(t-1)+comb(2*t-3,3)
        upper=n*n+4+outside
        goal=(n+6)*(n*n+2)//6
        print('n',n,'upper N6',upper,'goal',goal,'slack',goal-upper)
        if t>=2:assert goal-upper==2*t*t+12*t-3
        assert upper<goal
    print('OK flag extension bound')

if __name__=='__main__':
    if not __debug__:raise SystemExit('Run without -O.')
    p=home/'flag_cliques.json'
    if '--generate' in sys.argv:
        data=generate()
        p.write_text(json.dumps(data,separators=(',',':')).replace('],','],\n'),encoding='utf-8')
    verify(json.loads(p.read_text(encoding='utf-8')))
