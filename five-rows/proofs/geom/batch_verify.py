"""Replay batch_lift.cpp certificates with Python arbitrary-precision integers.
Run: py batch_verify.py classes40.txt proof.cov [--clauses] [--max40]
Pass --max40 ONLY for certificates conditional on E(5,6)<=40.
All 40 masks in a row are used. Optional raw paircheck inputs are also accepted.
"""
import sys,time
from pathlib import Path
from itertools import combinations
from collections import Counter,defaultdict
import support_lift as lib

def parse(row):
    x=row.split()
    if len(x)==40:
        S=set(map(int,x))
    else:
        n,q=map(int,x[:2])
        assert 40<=n<=56 and 0<=q<1<<n and q.bit_count()==40
        K=list(map(int,x[2:2+n]));assert len(K)==n
        S={f for i,f in enumerate(K) if q>>i&1}
    assert len(S)==40 and all(f in lib.W5 for f in S)
    assert all(any(a&f for f in S) for a in lib.bits(lib.V))
    return S

# Static expressions. GP terms are the three products ab*cd, ac*bd, ad*bc.
GP=[(a,b,c,d,e,f) for ((a,b,_),(c,d,_),(e,f,_)) in lib.GP]
DOWN={f:tuple(t for t in range(lib.V+1) if t&f==t) for f in lib.W5}
UP={f:tuple((f|a,lib.parity(f,a)) for a in lib.bits(lib.V^f)) for f in lib.W5}
SINGLE=defaultdict(int)
for j,w in enumerate(lib.W7):
    for a in lib.bits(w):
        SINGLE[w^a,lib.parity(w,a)]|=1<<j
W7SET=(1<<len(lib.W7))-1
# Every colour class C at triple T must exclude some member of each
# anchor F.  Hence if C (including T) already contains F minus a, that
# label a is forbidden in C.  Precompute all such implications.
SUPER={f:tuple(t for t in range(lib.V+1) if t&f==f) for f in lib.W5}
FORBID={f:tuple((t^a,a) for t in SUPER[f] for a in lib.bits(f)) for f in lib.W5}
ORDER={t:j for j,t in enumerate(lib.W3)}
GTERM={f:tuple((ORDER[f^a],a,lib.parity(f,a)) for a in lib.bits(f)) for f in lib.W4}

def fast_gale(S):
    missing=[0]*(lib.V+1)
    for f in S:
        for t,a in FORBID[f]:missing[t]|=a
    def close(sign,pos,neg,init,extra):
        # q lists triples requiring another look, initial signed minors are
        # put in a separate list. Adding a minor affects four triples.
        todo=[]
        def assign(y,h):
            if sign[y]:return sign[y]==h
            sign[y]=h
            for j,a,e in GTERM[y]:
                if e==h:pos[j]|=a
                else:neg[j]|=a
                todo.append(j)
            return True
        for v in init:
            if not assign(abs(v),1 if v>0 else -1):return False
        # All new clauses from extra that were already unit at the base.
        if extra:
            for j,t in enumerate(lib.W3):
                x=extra & ~pos[j]
                if not x:return False
                if x&(x-1)==0 and not assign(t|x,-lib.parity(t,x)):return False
                x=extra & ~neg[j]
                if not x:return False
                if x&(x-1)==0 and not assign(t|x,lib.parity(t,x)):return False
        else:todo.extend(range(len(lib.W3)))
        for j in todo:
            p,m=pos[j],neg[j];t=lib.W3[j]
            unassigned=lib.V^(p|m)
            force_neg,force_pos=missing[p]&unassigned,missing[m]&unassigned
            if extra:
                x=extra&~p
                if not x:return False
                if x&(x-1)==0:force_neg|=x
                x=extra&~m
                if not x:return False
                if x&(x-1)==0:force_pos|=x
            if force_neg&force_pos:return False
            for a in lib.bits(force_neg):
                if not assign(t|a,-lib.parity(t,a)):return False
            for a in lib.bits(force_pos):
                if not assign(t|a,lib.parity(t,a)):return False
        # Simultaneous assignments may already have completed a one-colour
        # clause.  Check this explicitly, including the clauses for extra.
        return all(not forbidden[x] and (not extra or extra&~x) for x in pos+neg)
    forbidden=[False]*(lib.V+1)
    for f in S:
        for t in SUPER[f]:forbidden[t]=True
    g=[0]*(lib.V+1);p=list(lib.W3);m=list(lib.W3)
    if not close(g,p,m,[abs(lib.W5_terms[min(S)][0])],0):return None
    potential=set()
    needed=set(S)
    for f,terms in lib.W5_terms.items():
        signs={g[x] if x>0 else -g[-x] for x in terms}
        if -1 in signs and 1 in signs:continue
        if 0 not in signs:needed.add(f);potential.add(f);continue
        for h in (-1,1):
            if -h in signs:continue
            if close(g.copy(),p.copy(),m.copy(),[x*h for x in terms],f):
                potential.add(f)
                break
    if not needed<=potential:return None
    return constrain(potential,needed)

def force_k(S):
    unknown=[0]*(lib.V+1)
    first=next((x for x in sorted(S) if any((x^y).bit_count()==2 for y in S)),min(S))
    unknown[UP[first][0][0]]=1
    face=set().union(*(DOWN[f] for f in S))
    rows=[UP[f] for f in S]
    circuits=lib.W7_terms
    terms=GP
    k=unknown
    while True:
        changed=False
        for R in rows:
            vals={k[y]*a for y,a in R}
            if 1 in vals and -1 in vals:return None
            if len(vals)==2:
                h=sum(vals)
                for y,a in R:k[y]=h*a
                changed=True
        remaining=[]
        for W in circuits:
            pos=neg=free=0
            for y,e,a in W:
                h=k[y]*e
                if h==1:pos|=a
                elif h==-1:neg|=a
                else:free|=a
            if pos not in face and neg not in face:continue
            if pos|free in face or neg|free in face:return None
            for y,e,a in W:
                if not a&free:continue
                l=(pos|free)^a in face
                r=(neg|free)^a in face
                if l and r:return None
                if l or r:k[y]=e if l else -e;changed=True
            remaining.append(W)
        circuits=remaining
        future=[]
        for t in terms:
            a,b,c,d,e,f=t
            x=k[a]*k[b];y=-k[c]*k[d];z=k[e]*k[f]
            h=x+y+z
            if h in (-3,3):return None
            if h in (-2,2):
                if not x:i,j,u=a,b,-h//2
                elif not y:i,j,u=c,d,h//2
                else:i,j,u=e,f,-h//2
                if k[i]:k[j]=u*k[i];changed=True;continue
                if k[j]:k[i]=u*k[j];changed=True;continue
            # Keep only the relations still capable of forcing a new sign.
            if (x==0)+(y==0)+(z==0)>=2 or h in (-2,2):future.append(t)
        terms=future
        if not changed:
            return {y:k[y] for y in lib.W6 if k[y]}

def directions(O,K):
    """For each state list directly the witnessing 7-sets of either direction.
    The two witnesses for a conflicting pair must have a common 7-set.
    Bits for the 330 possible witnesses are processed in parallel.
    """
    not_minus=[0]*1025
    not_plus=[0]*1025
    for j,W in enumerate(lib.W7_terms):
        bit=1<<j
        for y,e,a in W:
            t=K.get(y,0)*e
            if t>=0:not_minus[a]|=bit
            if t<=0:not_plus[a]|=bit
    left=[];right=[]
    for y,v in O:
        p=m=0
        for a in lib.bits(lib.V^y):
            p|=not_minus[a]
            m|=not_plus[a]
        # An unknown minor on this state is assigned v. For omitted a,
        # only W = y + a changes, exactly the precomputed singleton sets.
        left.append((W7SET^p)|SINGLE[y,-v])
        right.append((W7SET^m)|SINGLE[y,v])
    return left,right

def constrain(P,H):
    """H <= actual <= P, independently for each set of six labels."""
    while True:
        off=set();on=set()
        for y in lib.W6:
            q={y^a for a in lib.bits(y)}
            f=q&H;r=(q&P)-H
            if len(f)>2 or len(f)==1 and not r:return None
            if len(f)==2 or not f and len(r)==1:off.update(r)
            if len(f)==1 and len(r)==1:on.update(r)
        if on&off:return None
        if not (on|off):return P,H
        P=P-off;H=H|on

def witness_of_size(G,t):
    """Independently decide whether a stable set of target size can exist.
    In a prefix covered by k cliques there are at most k members.
    """
    def visit(z,n):
        if not n:return True
        if z.bit_count()<n:return False
        classes=[]
        q=z
        while q:
            w=q;c=0
            while w:
                bit=w&-w;i=bit.bit_length()-1
                w&=G[i]
                q^=bit;c|=bit
            classes.append(c)
            if len(classes)+q.bit_count()<n:return False
        while len(classes)>=n:
            c=classes.pop()
            while c:
                i=c.bit_length()-1;bit=1<<i
                c^=bit;z^=bit
                if visit(z&~G[i],n-1):return True
        return False
    return visit((1<<len(G))-1,t)

def oriented(H):
    # Edges of a signed graph on circuits instead of an assignment to minors.
    occ=defaultdict(list)
    for f in H:
        for i,x in enumerate(lib.bits(f)):
            occ[f^x].append((f,(-1)**i))
    edges=defaultdict(list)
    for lnk in occ.values():
        for (f,v),(g,u) in combinations(lnk,2):
            edges[f].append((g,v*u))
            edges[g].append((f,u*v))
    signs={}
    for root in H:
        if root in signs:continue
        queue=[root]
        signs[root]=1
        for a in queue:
            for b,d in edges[a]:
                target=signs[a]*d
                if b not in signs:signs[b]=target;queue.append(b)
                elif signs[b]!=target:return False
    return True

def check(S,source,stats,max40=False,clauses=False,cap=37):
    K=force_k(S)
    if K is None:
        assert next(source)==['k'];stats['K impossible']+=1
        return
    sets=lib.possible_gale(S) if clauses else fast_gale(S)
    if sets is None:
        assert next(source)==['g'];stats['G impossible']+=1
        return
    P,H=sets
    U,bonus=lib.candidates(S,P,K)
    O=[(y,v) for y in sorted(U) for v in [-1,1] if K.get(y,v)==v]
    A,B=directions(O,K)
    def conflict(i,j):
        return O[i][0]==O[j][0] or A[i]&B[j] or B[i]&A[j]
    def branch(P,H):
        cmd=next(source)
        known=constrain(P,H)
        if known is None:
            assert cmd==['x'];stats['empty branches']+=1
            return
        P,H=known
        if cmd==['gq']:
            assert not oriented(H)
            stats['G sign cycles']+=1
            return
        if cmd[0]=='s':
            assert len(cmd)==2
            f=int(cmd[1]);assert f in P-H
            stats['splits']+=1
            branch(P-{f},H);branch(P,H|{f})
            return
        b=0 if max40 else len(P&set(bonus))
        extra=P-S
        active=[i for i,(y,v) in enumerate(O) if any((y^a) in extra for a in lib.bits(y))]
        if cmd==['d']:
            G=[sum(1<<l for l,j in enumerate(active) if i!=j and conflict(i,j)) for i in active]
            assert not witness_of_size(G,cap+1-b)
            stats['independent set']+=1
            return
        assert len(cmd)==2 and cmd[0]=='c' and len(cmd[1])==len(O)
        g=defaultdict(list)
        for i in active:
            c=cmd[1][i]
            assert c in 'ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz'
            g[c].append(i)
        assert len(g)+b<=cap
        for L in g.values():
            assert all(conflict(i,j) for i,j in combinations(L,2))
        stats['clique covers']+=1
    branch(P,H)

def audit(lines,proof,max40=False,clauses=False,tight=False):
    if tight and not max40:raise ValueError("--tight requires --max40")
    if max40:
        if next(proof,None)!=['!','assume-E5x6-at-most-40']:
            raise ValueError('The certificate must explicitly carry the --max40 assumption')
        print('CONDITIONAL: assuming E(5,6)<=40, including artificial pair; b=0.',flush=True)
    if tight:
        if next(proof,None)!=["!","exterior-at-most-35"]:raise ValueError("Expected stronger exterior certificate")
        print("Checking 35-state cap for every leaf.",flush=True)
    counts=Counter()
    for i,line in enumerate(lines,1):
        hdr=next(proof)
        if hdr==['!','assume-E5x6-at-most-40']:
            raise ValueError('Conditional proof: --max40 is required at verification')
        assert hdr==['@',str(i)]
        check(parse(line),proof,counts,max40,clauses,35 if tight else 37)
        counts['inputs']+=1
        if i%100==0:print(i,dict(counts),flush=True)
    assert counts['inputs'] and next(proof,None) is None
    return counts

if __name__=='__main__':
    if not __debug__:raise SystemExit('Run without -O')
    t=time.perf_counter()
    flags=set(sys.argv[3:])
    if len(sys.argv)<3 or not flags<={'--max40','--clauses','--tight'}:
        raise SystemExit('py batch_verify.py input.txt proof.cov [--clauses] [--max40] [--tight]')
    with open(sys.argv[1],encoding='utf-8-sig') as f,open(sys.argv[2],encoding='ascii') as g:
        counts=audit((x for x in f if x.strip()),(x.split() for x in g if x.strip()),"--max40" in flags,"--clauses" in flags,"--tight" in flags)
    print('OK',dict(counts),'seconds',round(time.perf_counter()-t,3))

