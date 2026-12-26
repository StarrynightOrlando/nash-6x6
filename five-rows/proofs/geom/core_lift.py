"""Check that the 7-core family of strong.py cannot lift above the 6-row target.
Run py core_lift.py. Only Python's standard library. Option --compare-core
also compares the earlier core7.json and compact7.json flags. --generate
rebuilds the clique-cover witness deterministically (takes longer).
"""
from pathlib import Path
from itertools import combinations as choose, product
from functools import lru_cache
from collections import defaultdict
from math import comb
import json
import ast
import sys

home=Path(__file__).resolve().parent
cert=home.parents[1]/'certificates'
tree=ast.parse((cert/'strong.py').read_text(encoding='utf-8-sig'))
DATA={x.targets[0].id:ast.literal_eval(x.value) for x in tree.body
      if isinstance(x,ast.Assign) and isinstance(x.targets[0],ast.Name)
      and x.targets[0].id in ('K','G')}
OLD=tuple(range(7))
DIGITS='0123456789abcdefghijklmnopqrstuvwxyz'

def det(M):
    a=[list(r) for r in M]
    if not a:return 1
    prev=sign=1
    for i in range(len(a)-1):
        p=next((k for k in range(i,len(a)) if a[k][i]),None)
        if p is None:return 0
        if p!=i:a[p],a[i],sign=a[i],a[p],-sign
        for j in range(i+1,len(a)):
            for k in range(i+1,len(a)):
                a[j][k],r=divmod(a[j][k]*a[i][i]-a[j][i]*a[i][k],prev)
                assert r==0
        prev=a[i][i]
    return sign*a[-1][-1]

def prefix(table,old):
    v=det([table[i][:len(old)] for i in old])
    assert v
    return (v>0)-(v<0)

@lru_cache(None)
def flag(d,old):
    assert len(old)<=d and tuple(sorted(old))==old
    return prefix(DATA['K' if d==6 else 'G'],old)

def compare():
    for path in ('core7.json','compact7.json'):
        data=json.loads((cert/path).read_text(encoding='utf-8-sig'))
        n=0
        for key,d in [('K',6),('G',4)]:
            for a in range(d+1):
                for f in choose(OLD,a):
                    assert flag(d,f)==prefix(data[key],f)
                    n+=1
        print(path,n,'prefix signs checked')

@lru_cache(None)
def gsign(q):
    # q is a sorted 4-set. Only items in the same pair can be inverted.
    s=sum((j-7)%2 for j in q if j>=7)
    s+=sum(j>=7 and not (j-7)%2 and j+1 in q for j in q)
    return (-1)**s*flag(4,tuple(j for j in q if j<7))

@lru_cache(None)
def positive(f):
    v=gsign(f[1:])
    return all((-1)**i*gsign(f[:i]+f[i+1:])==v for i in range(1,5))

@lru_cache(None)
def possible(y):
    return any(positive(y[:j]+y[j+1:]) for j in range(6))

def support(f,v):
    # The first side, in the order "sorted f, appended vertex x".
    return len({(-1)**sum(j>x for j in f)*flag(6,tuple(sorted(i for i in f+(x,) if i<7)))
                for x in v if x not in f})==1

def words(q):
    """Occupied pairs in order after the first 12 tail labels.
    Omitting an entire pair changes neither parity nor adjacent swaps.
    """
    for k in range((q+1)//2,q+1):
        for st in product((1,2,3),repeat=k):
            if k+st.count(3)!=q:continue
            yield tuple(2*i+j for i,m in enumerate(st) for j in (0,1) if m&(1<<j))

def small(t):
    """Admissible external 6-sets after cancellation of double boundary cases."""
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

def initial():
    # q=0 or q=1; represent a single arc label by 7.
    return {f for f in choose(range(8),6)
            if possible(f) or (f[-1]==7 and possible(f[:-1]+(8,)))}

def partial(c):
    # All possible second-last arc positions c and final positions v.
    # v=c+1,c+2,c+3 cover the only pair swap and both remaining parities.
    b=7+c
    return {f for f in choose(range(b),4)
            if any(possible(f+(b,v)) for v in range(b+1,b+4))}

def short_tail():
    # Four-prefix contains zero or one label from the later part (>18).
    T=set()
    for delta in (0,1):
        for a in words(2+delta):
            q=tuple(19+j for j in a)
            for x in choose(range(19),4-delta):
                if possible(x+q):T.add(x+((19,) if delta else ()))
    return T

def intervals():
    # Tetrahedral prefix contains two or three labels from the later part.
    order=[0,5,4,6]+list(range(19,6,-1))+[3,2,1]
    assert set(order)==set(range(20))
    for i,j in choose(order,2):
        orient=flag(6,tuple(x for x in sorted((i,j)) if x<7))
        assert orient*(-1 if i>j else 1)==-1
    for last,p in product((False,True),(0,1)):
        T=set()
        for delta in (0,1):
            for a in words(4+delta):
                if a[delta]%2!=p:continue
                if last and a[delta+2]-a[delta]!=2:continue
                q=tuple(19+j for j in a)
                for x in choose(range(19),2-delta):
                    if possible(x+q):T.add(x+((19,) if delta else ()))
        if p or last:assert (2,3) not in T
        if p and last:assert (4,6) not in T
        # Both endpoints of each interval are distinct compressed labels.
        v=0;cap=0
        for j in range(1,len(order)):
            if any(tuple(sorted([order[i],order[j]])) in T for i in range(v,j)):
                cap+=1;v=j
        assert cap<=19-p-int(last)
        print('last',int(last),'parity',p,'candidate intervals',len(T),'capacity',cap)

def items():
    for t in (2,3,4,5):
        h=small(t)
        for c in range(-1,2*t-1):yield f't{t}.{c}',h[c]
    yield 'initial',initial()
    for c in range(16):yield f'B{c}',partial(c)
    yield 'short',short_tail()

def bits(m):
    while m:
        yield m&-m
        m&=m-1

def graph(A):
    """Every edge is certified by a signed circuit of the contracted flags."""
    d=len(A[0])
    assert d in (4,6) and all(len(f)==d for f in A)
    labels=sorted(set().union(*map(set,A)))
    at=defaultdict(int)
    for i,f in enumerate(A):
        m=sum(1<<j for j in f)
        t=m
        while t:
            at[t]|=1<<i
            t=(t-1)&m
    g=[0]*len(A)
    for W in choose(labels,d+1):
        p=q=0
        for j,x in enumerate(W):
            core=tuple(i for i in W if i!=x and i<7)
            if (-1)**j*flag(6,core)>0:p|=1<<x
            else:q|=1<<x
        assert p and q
        a=at[p];b=at[q]
        if a and b:
            for x in bits(a):g[x.bit_length()-1]|=b
            for x in bits(b):g[x.bit_length()-1]|=a
    return g

def greedy(g):
    """Optional producer. Correctness is checked independently of this order."""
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

def test(write=False):
    intervals()
    path=home/'core_cliques.json'
    data={} if write else json.loads(path.read_text(encoding='utf-8'))
    bounds={}
    for name,F in items():
        A=sorted(F);g=graph(A)
        codes=[''.join(DIGITS[x] for x in f) for f in A]
        ix={w:i for i,w in enumerate(codes)}
        if write:data[name]=[[codes[i] for i in row] for row in greedy(g)]
        groups=data[name]
        covered=set()
        for row in groups:
            assert row and len(set(row))==len(row)
            assert all((g[ix[i]]>>ix[j])&1 for i,j in choose(row,2))
            covered.update(row)
        assert covered==set(codes)
        bounds[name]=len(groups)
        print(name,len(A),'compressed candidates,',len(groups),'cliques')
    if write:path.write_text(json.dumps(data,separators=(',',':')).replace('],','],\n'),encoding='utf-8')
    assert bounds['initial']<=6 and bounds['short']<=133
    def B(c):
        if c<16:return bounds[f'B{c}']
        s=c-12
        z=133+sum(19-(j%2)-int(j in (0,s-2)) for j in range(s-1))
        z+=comb(s-2,2)-(s-4)//2
        assert z==(c*c+7*c)//2+4
        return z
    for t in range(2,15):
        n=2+2*t
        if t<6:h=sum(bounds[f't{t}.{c}'] for c in range(-1,2*t-1))
        else:h=bounds['initial']+sum(B(c) for c in range(2*t-1))
        top=n*n+2*n-8+h;goal=(n+6)*(n*n+2)//6
        assert goal>top
        if t>=9:assert goal-top==t+14
        print('t',t,'n',n,'N6 bound before parity',top,'target',goal,'slack',goal-top)
    print('OK 7-core extension bound')

if __name__=='__main__':
    if not __debug__:raise SystemExit('Run without -O')
    if '--compare-core' in sys.argv:compare()
    test('--generate' in sys.argv)
