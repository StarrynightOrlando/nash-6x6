"""Independent extension upper bound by incompatibility clique covers."""
from countercheck import witness,clear
from itertools import combinations as choose
from collections import defaultdict, Counter
import json,pathlib
HERE=pathlib.Path(__file__).resolve().parent
RAW=HERE.parents[1]/'search/real/near6_record.game.json'
U=frozenset(range(11))
def masks(S,r):return map(frozenset,choose(sorted(S),r))
def show(s): return ''.join(format(i,'x') for i in sorted(s))
def signs(s,i):return (-1)**sum(j>i for j in s)
def solve_data(path=RAW):
    obj=json.loads(path.read_text())
    R=obj['row_labels'];C=obj['column_labels']
    assert frozenset(R+C)==U
    A=clear(obj['A']);B=list(zip(*clear(obj['B'])))
    K={frozenset(R)};P={frozenset(R)}
    for k in range(1,6):
        for I in choose(range(5),k):
            for J in choose(range(6),k):
                f=frozenset([R[i] for i in range(5) if i not in I]+[C[j] for j in J])
                if witness(A,I,J):P.add(f)
                if witness(B,J,I):K.add(f)
    return K,P

def initial(K):
    # Every old supporting hyperplane signs all determinant extensions.
    known={}
    pending=set(K)
    while pending:
        for f in pending:
            tests=[(f|{i},signs(f,i)) for i in U-f]
            if not known or any(x in known for x,t in tests):break
        else:raise ValueError("facet graph disconnected")
        v=next((known[x]*t for x,t in tests if x in known),1)
        for x,t in tests:assert known.setdefault(x,t*v)==t*v
        pending.remove(f)
    return known

def gp(K,known):
    for rnd in range(1000):
        before=len(known)
        for t in masks(U,4):
            for a,b,c,d in choose(sorted(U-t),4):
                terms=[(t|{a,b},t|{c,d},1),(t|{a,c},t|{b,d},-1),(t|{a,d},t|{b,c},1)]
                v=[z*known.get(x,0)*known.get(y,0) for x,y,z in terms]
                assert abs(sum(v))<=2
                if abs(sum(v))==2:
                    x,y,z=terms[v.index(0)]
                    if x in known:known[y]=-sum(v)//2*z*known[x]
                    if y in known:known[x]=-sum(v)//2*z*known[y]
        for x in masks(U,5):
            if x in K:continue
            pp=[(x|{j},signs(x,j)) for j in U-x]
            v=[b*known.get(y,0) for y,b in pp]
            assert abs(sum(v))<len(v)
            if abs(sum(v))==len(v)-1:
                y,b=pp[v.index(0)]
                known[y]=(1 if sum(v)<0 else -1)*b
        for t in masks(U,7):
            a={j for j in t if known.get(t-{j},0)*signs(t,j)>0}
            b={j for j in t if known.get(t-{j},0)*signs(t,j)<0}
            z=t-a-b
            for y,q in [(a,1),(b,-1)]:
                assert not any((y|z)<=f for f in K)
                for j in z:
                    if any((y|(z-{j}))<=f for f in K):
                        x=t-{j};v=q*signs(t,j)
                        assert known.setdefault(x,v)==v
        if before==len(known):return known
    raise RuntimeError()

def candidates(K,P):
    S=K&P
    E={}
    for x in masks(U,6):
        v=[t for t in masks(x,5) if t in P]
        assert len(v) in (0,2)
        if v:E[x]=v
    F=[f for f,t in E.items() if not set(t)<=S]
    return F,len(E)
def conflict(F,known):
    R=defaultdict(set)
    for t in masks(U,7):
        a={j for j in t if known.get(t-{j},0)*signs(t,j)>0}
        b={j for j in t if known.get(t-{j},0)*signs(t,j)<0}
        for x in F:
            if not (t-a)<=x:continue
            for y in F:
                if (t-b)<=y:
                    assert x!=y
                    R[x].add(y);R[y].add(x)
    return R
def validate(F,R,groups):
    assert set(F)=={x for g in groups for x in g}
    assert all(v in R[u] for g in groups for u,v in choose(g,2))
    print('graph',len(F),sum(len(R[x]) for x in F)//2,'clique cover',len(groups),'sizes',dict(Counter(map(len,groups))))
if __name__=='__main__':
    if not __debug__:raise SystemExit("Run with assertions enabled")
    K,P=solve_data();F,n=candidates(K,P)
    assert (len(K),len(P),len(K&P),n,len(F))==(54,65,40,195,120)
    print('K,L,intersection,edges,useful candidates',len(K),len(P),len(K&P),n,len(F))
    for mode in ('facet','closure'):
        known=initial(K)
        if mode=='closure':gp(K,known)
        print(mode,len(known),'forced signs')
        R=conflict(F,known)
        f=HERE/('cover_'+mode+'.txt')
        if f.exists():
            groups=[[frozenset(int(c,16) for c in x) for x in row.split()] for row in f.read_text().splitlines()]
            validate(F,R,groups)
            assert len(groups)==(31 if mode=='facet' else 21)
        else:raise FileNotFoundError(f)
