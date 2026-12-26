"""Independent integer audit of the 7-core growth argument and all covers.
Does not import core_lift.py or strong.py. Reads the two K,G literal arrays.
The audit takes 11 blocks at once to represent every shifted test using <=5
occupied later blocks. Uses determinant expansions on actual integer arc rows.
"""
from pathlib import Path
from itertools import combinations as C
from functools import lru_cache
from collections import defaultdict, Counter
import json
import ast
import sys
import time

root=Path(__file__).resolve().parent
cert=root.parents[1]/'certificates'
tree=ast.parse((cert/'strong.py').read_text(encoding='utf-8-sig'))
old={x.targets[0].id:ast.literal_eval(x.value) for x in tree.body
     if isinstance(x,ast.Assign) and isinstance(x.targets[0],ast.Name)
     and x.targets[0].id in ('K','G','BASE')}
assert old['BASE']==512
book=json.loads((root/'core_cliques.json').read_text(encoding='utf-8'))
ident='0123456789abcdefghijklmnopqrstuvwxyz'

def tables(t):
    m=7+2*t
    def arc(x,r):
        return tuple((-1)**(j+1)*x**j for j in range(r))
    K=old['K']+tuple(arc(512+2*t-j,6) for j in range(2*t))
    G=old['G']+tuple(tuple((-1)**j*y for y in arc(512+2*t-(j^1),4)) for j in range(2*t))
    assert all(x[1]>0 for x in K)
    return K,G

def expand(A):
    # Expanding along the final column retains prefix columns in each term.
    @lru_cache(None)
    def D(F):
        k=len(F)
        if not k:return 1
        return sum((-1)**(k-1-i)*A[j][k-1]*D(F[:i]+F[i+1:]) for i,j in enumerate(F))
    r=len(A[0])
    sig={}
    for F in C(range(len(A)),r):
        x=sum((-1)**(r-1-i)*A[j][r-1]*D(F[:i]+F[i+1:]) for i,j in enumerate(F))
        assert x
        sig[F]=1 if x>0 else -1
    D.cache_clear()
    return sig

def exact(t):
    K,G=tables(t)
    h=expand(K);g=expand(G)
    # No assumption of the formula for the orientation of a mixed K subset.
    classes={}
    for y,z in h.items():
        a=tuple(j for j in y if j<7)
        assert classes.setdefault(a,z)==z
    V=range(len(K))
    P={f for f in C(V,5)
       if len({(-1)**i*g[f[:i]+f[i+1:]] for i in range(5)})==1}
    S={f for f in P if len({h[tuple(sorted(f+(j,)))]*(-1)**sum(x>j for x in f)
                             for j in V if j not in f})==1}
    n=2*t+2
    assert len(S)==n*n+2*n-8
    print('integer t',t,'K signs',len(h),'G signs',len(g),'P',len(P),'S',len(S),flush=True)
    return h,P,S

def bit(F):return sum(1<<j for j in F)
def pattern(F):return ''.join(ident[x]for x in F)

def direct_groups(t):
    h,P,S=exact(t)
    V=range(7+2*t)
    groups=defaultdict(set)
    if t<6:
        for y in C(V,6):
            if all(f not in P or f in S for f in C(y,5)):continue
            if y[4]<7:
                groups[f't{t}.-1'].add(y[:5]+(min(y[5],7),))
            else:groups[f't{t}.{y[4]-7}'].add(y[:4])
        return h,groups
    assert t==11
    intervals=defaultdict(set)
    pure=0
    for y in C(V,6):
        active=any(f in P for f in C(y,5))
        if not active:continue
        if y[4]<7:
            groups['initial'].add(y[:5]+(min(7,y[5]),))
            continue
        c=y[4]-7
        if c<16:groups[f'B{c}'].add(y[:4])
        # Include every possible compressed tail, even c=12,13,14,15.
        if c<12:continue
        later=[j for j in y[:4] if j>=19]
        if len(later)<=1:
            groups['short'].add(y[:3]+(min(19,y[3]),))
        elif len(later)<=3:
            j=y[2]-19
            islast=y[4]==y[2]+2
            q=(y[0],min(19,y[1]))
            intervals[0,j%2].add(q)
            if islast:intervals[1,j%2].add(q)
        else:
            pure+=1
            if y[0]%2==0 and y[3]==y[0]+3:
                # Odd local start. Every critical prefix must be inactive.
                assert y[4]<=y[0]+4
    seq=[0,5,4,6]+list(range(19,6,-1))+[3,2,1]
    # The final four real arc points make the rank-two orientation test.
    for i,j in C(seq,2):
        assert (-1)**(i>j)*h[tuple(sorted((i,j)))+(25,26,27,28)]==-1
    for a,p in ((0,0),(0,1),(1,0),(1,1)):
        T=intervals[a,p]
        # Independent dynamic programming for interior-disjoint intervals.
        dp=[0]
        for j in range(1,len(seq)):
            dp.append(max([dp[-1]]+[dp[i]+1 for i in range(j)
                   if tuple(sorted((seq[i],seq[j]))) in T]))
        assert dp[-1]<=19-a-p
        print('intervals',a,p,len(T),dp[-1])
    print('actual all-later candidates',pure)
    return h,groups

def verify():
    allgroups={}
    for t in (2,3,4,5,11):
        h,groups=direct_groups(t)
        allgroups.update(groups)
    assert set(allgroups)==set(book)
    # For every claimed incompatible pair, find a certificate restricted
    # to the union of the two states, using actual integer K determinants.
    witness={}
    def circuit(W):
        if W in witness:return witness[W]
        tail=tuple(range(29-(7-len(W)),29))
        p=q=0
        for j,u in enumerate(W):
            f=W[:j]+W[j+1:]+tail
            if h[f]==(-1)**j:p|=1<<u
            else:q|=1<<u
        assert p and q
        witness[W]=(p,q)
        return p,q
    def incompatible(U,V):
        x,y=bit(U),bit(V)
        common=sorted(set(U)|set(V))
        for W in C(common,len(U)+1):
            p,q=circuit(W)
            if p&~x==0 and q&~y==0 or p&~y==0 and q&~x==0:return True
        return False
    pairs=0;cells=0
    for name,G in allgroups.items():
        parts=book[name]
        r={pattern(v):v for v in G}
        assert set().union(*map(set,parts))==set(r)
        for group in parts:
            assert len(group)==len(set(group))
            for u,v in C(group,2):
                assert incompatible(r[u],r[v]),(name,u,v)
                pairs+=1
        cells+=len(G)
    print('cover tables',len(allgroups),'states',cells,'pairs',pairs,'witness sets',len(witness))
    # Exhaust both parities at the first possible gap and all larger swaps.
    for i in range(1,20,2):
        for s in range(i+5,i+20):
            for v in range(s+1,s+6):
                z=sorted(j^1 for j in [i,i+1,i+2,i+3,s,v])
                assert [j%2 for j in z[:4]]==[0,0,1,1]
                for f in C(z,5):
                    assert any((x-y)%2==0 for x,y in zip(f,f[1:]))
    print('OK independent audit')

if __name__=='__main__':
    if not __debug__:raise SystemExit('Run without -O')
    verify()
