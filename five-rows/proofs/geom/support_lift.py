"""Deterministic extension test for a 40-set anchor in dimension (5,6).

Only the 40 five-label sets are input. No solver, geometry catalogue, random
order, or floating point. See the article for the argument.
"""
from itertools import combinations as combinations
from collections import defaultdict, Counter
from pathlib import Path
import json
import sys
import time

V=(1<<11)-1
def bits(x):
    while x:
        a=x&-x
        yield a
        x^=a
def sets(k):
    return [sum(c) for c in combinations(bits(V),k)]
def parity(t,a):
    return (-1)**(t&(a-1)).bit_count()
def dims(t):
    return ''.join('0123456789abcdefghijklmnopqrstuvwxyz'[a.bit_length()-1] for a in bits(t))
def configure(n=6):
    global V,W3,W4,W5,W6,W7,W7_terms,W5_terms,GP
    V=(1<<(n+5))-1
    W3,W4,W5,W6,W7=[sets(k) for k in range(3,8)]
    W7_terms=[[(w^a,parity(w,a),a) for a in bits(w)] for w in W7]
    W5_terms={f:tuple(parity(f,a)*(f^a) for a in bits(f)) for f in W5}
    GP=[]
    for t in W4:
        for a,b,c,d in combinations(bits(V^t),4):
            GP.append(((t|a|b,t|c|d,1),(t|a|c,t|b|d,-1),(t|a|d,t|b|c,1)))
configure()
def force_coherent(S,side):
    """Propagate a supported-face orientation (K) or positive signs (G)."""
    groups=[]
    for f in sorted(S):
        if side=='K':
            groups.append(tuple(parity(f,x)*(f|x) for x in bits(V^f)))
        else:
            groups.append(W5_terms[f])
    known={abs(groups[0][0]):1}
    while True:
        before=len(known)
        for group in groups:
            values={known.get(abs(v),0)*(1 if v>0 else -1) for v in group}
            if {-1,1}<=values:return None
            if len(values)==2:
                for v in group:known[abs(v)]=sum(values)*(1 if v>0 else -1)
        if len(known)==before:return known

def project_clauses(f):
    for t in W3:
        c=tuple(parity(t,a)*(t|a) for a in bits(f&~t))
        yield c
        yield tuple(-v for v in c)

def propagate(base,occ,extra=(),initial=()):
    """Unit propagation of sign clauses with a closed base assignment."""
    fixed=set(base)
    queue=list(initial)
    more=defaultdict(list)
    def scan(c):
        missing=None
        for v in c:
            if v in fixed:return True
            if -v not in fixed:
                if missing is not None:return True
                missing=v
        if missing is None:return False
        queue.append(missing)
        return True
    for c in extra:
        if not scan(c):return None
        for v in c:more[-v].append(c)
    for v in queue:
        if -v in fixed:return None
        if v in fixed:continue
        fixed.add(v)
        for c in occ.get(v,()):
            if not scan(c):return None
        for c in more.get(v,()):
            if not scan(c):return None
    return fixed

def possible_gale(S):
    g=force_coherent(S,'G')
    if g is None:return None
    occ=defaultdict(list)
    for f in sorted(S):
        for c in project_clauses(f):
            for v in c:occ[-v].append(c)
        terms=W5_terms[f]
        for x,y in zip(terms,terms[1:]+terms[:1]):
            for v in (-x,y):occ[-v].append((-x,y))
    base=propagate(set(),occ,initial=[i*s for i,s in g.items()])
    if base is None:return None
    possible=set()
    forced=set()
    for f,terms in W5_terms.items():
        signs={1 if x in base else -1 if -x in base else 0 for x in terms}
        if {-1,1}<=signs:continue
        if 0 not in signs:possible.add(f);forced.add(f);continue
        for s in (-1,1):
            if -s in signs:continue
            if propagate(base,occ,project_clauses(f),[s*v for v in terms]) is not None:
                possible.add(f)
                break
    if not S<=possible:return None
    forced.update(S)
    assert S<=forced<=possible
    while True:
        old=(len(possible),len(forced))
        for y in W6:
            h={y^a for a in bits(y)}&possible
            r=h&forced
            if len(r)>2 or len(r)==1 and len(h)<2:return None
            if len(r)==2:possible-=h-r
            if len(r)==1 and len(h)==2:forced|=h
            if len(h)==1:possible-=h
        if old==(len(possible),len(forced)):break
    return possible,forced

def kclose(S,known=None):
    if known is None:known=force_coherent(S,'K')
    if known is None:return None
    face={t for t in range(V+1) if any(t&f==t for f in S)}
    while True:
        prev=len(known)
        for terms in W7_terms:
            pos=neg=free=0
            for y,e,a in terms:
                h=known.get(y,0)*e
                if h>0:pos|=a
                elif h<0:neg|=a
                else:free|=a
            for s,z in [(1,pos),(-1,neg)]:
                if (z|free) in face:return None
                if free:
                    for y,e,a in terms:
                        if free&a and ((z|free)^a) in face:
                            if known.get(y,s*e)!=s*e:return None
                            known[y]=s*e
        for rel in GP:
            signs=[known.get(i,0)*known.get(j,0)*e for i,j,e in rel]
            h=sum(signs)
            if abs(h)==3:return None
            if abs(h)==2:
                i,j,e=rel[signs.index(0)]
                if i in known:known[j]=-(h//2)*e*known[i]
                elif j in known:known[i]=-(h//2)*e*known[j]
        if len(known)==prev:return known

def candidates(S,P,known):
    bonus=[]
    for f in sorted(P-S):
        if not {-1,1}<={known.get(f|a,0)*parity(f,a) for a in bits(V^f)}:
            bonus.append(f)
    U=[]
    for y in W6:
        t={y^a for a in bits(y)}
        if len(t&P)>=2 and len(t&S)<2:U.append(y)
    return U,bonus

def signed_graph(U,known):
    O=[(y,s)for y in U for s in ([known[y]] if y in known else [-1,1])]
    adj=[0 for i in O]
    state={}
    for i,(y,s) in enumerate(O):
        state[y,s]=1<<i
        if i and O[i-1][0]==y:
            adj[i-1]|=1<<i;adj[i]|=1<<(i-1)
    for terms in W7_terms:
        pos=neg=free=0
        plus=minus=0
        for y,e,a in terms:
            h=known.get(y,0)*e
            if h>0:pos|=a
            elif h<0:neg|=a
            else:
                free|=a
                plus|=state.get((y,-e),0)
                minus|=state.get((y,e),0)
        A=pos|free;B=neg|free
        plus|=sum(1<<j for j,(y,s) in enumerate(O) if y&A==A)
        if not plus:continue
        minus|=sum(1<<l for l,(y,s) in enumerate(O) if y&B==B)
        assert not plus&minus
        for x in bits(plus):adj[x.bit_length()-1]|=minus
        for x in bits(minus):adj[x.bit_length()-1]|=plus
    return O,adj

def max_stable(adj,stop=None):
    best=[]
    calls=0
    def dfs(p,L):
        nonlocal best,calls
        calls+=1
        if len(L)>len(best):
            best=L
            if stop is not None and len(best)>=stop:return True
        if not p:return False
        q=p;groups=[];k=0
        while q:
            h=q;k+=1
            while h:
                x=h&-h;i=x.bit_length()-1
                groups.append((i,k))
                h&=adj[i];q^=x
        for i,k in groups[::-1]:
            if k+len(L)<=len(best):break
            p^=1<<i
            if dfs(p&~adj[i],L+[i]):return True
        return False
    dfs((1<<len(adj))-1,[])
    return best,calls

def test(S):
    assert len(S)==40 and all(f.bit_count()==5 and f&V==f for f in S)
    assert all(any(f&a for f in S) for a in bits(V))
    known=kclose(S)
    assert known is not None
    P,H=possible_gale(S)
    U,bonus=candidates(S,P,known)
    O,adj=signed_graph(U,known)
    M,calls=max_stable(adj,stop=38-len(bonus))
    return len(known),len(P),len(H),len(U),len(O),len(bonus),len(M),40+len(M)+len(bonus),calls

def getset(path):
    d=json.loads(Path(path).read_text(encoding='utf-8-sig'))
    if 'S' in d:return set(d['S'])
    if 'selected' in d:return {sum(1<<i for i in t) for t in d['selected']}
    raise ValueError('Missing support data')

if __name__=='__main__':
    assert __debug__
    src=Path(__file__).resolve().parents[2]/'search'/'real'/'supports40'
    paths=[Path(a) for a in sys.argv[1:]] or sorted(src.glob('w*.json'))
    print('file K-known P-max P-min Y states extra stable-or-stop total-or-stop calls time')
    for p in paths:
        t=time.perf_counter()
        ans=test(getset(p))
        print(p.name,*ans,round(time.perf_counter()-t,3),flush=True)



def support_options(P,H):
    """Enumerate supersets of H in P meeting each 6-label set in 0 or 2."""
    var=sorted(P-H)
    a={f:1<<j for j,f in enumerate(var)}
    cond=set()
    for y in W6:
        t={y^b for b in bits(y)}
        c=len(t&H);m=sum(a[f] for f in t if f in a)
        if c>2 or c==1 and not m:return []
        if m:cond.add((m,c))
    eq=sorted(cond)
    incidence=Counter(i for m,c in eq for i in bits(m))
    order=sorted(incidence,key=incidence.get,reverse=True)
    total=(1<<len(var))-1
    leaves=[]
    def visit(free,yes):
        while True:
            on=off=0
            for m,k in eq:
                h=k+(m&yes).bit_count();q=m&free
                if h>2 or h==1 and not q:return
                if h==2 or h==0 and q.bit_count()==1:off|=q
                if h==1 and q.bit_count()==1:on|=q
            if on&off:return
            if not (on|off):break
            yes|=on;free&=~(on|off)
        if not free:
            leaves.append(yes)
            return
        i=next(i for i in order if free&i)
        visit(free^i,yes)
        visit(free^i,yes|i)
    visit(total,0)
    return [H|{var[i.bit_length()-1] for i in bits(y)} for y in leaves]

