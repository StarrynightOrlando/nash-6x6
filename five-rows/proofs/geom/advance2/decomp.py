import sys
from pathlib import Path
from itertools import combinations
from collections import Counter,defaultdict
base=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(base/'search'/'eight'))
from fold import parse
def sub(X):
    return ''.join(format(i,'x') for i in sorted(X)) or '_'
def allrows():
    for p in [0,2,6]:
        for j,l in enumerate((base/'work'/'d15'/f'm15d12q0p{p}.reps').read_text().splitlines(),1):
            yield f'{p}_{j:02}',parse(l)
def decompose(T):
    u,p,sg,w=T
    M={i for i,c in enumerate(w) if sum(c)==3 and sum(map(bool,c))==3 and all(t>=p or not a for t,a in enumerate(c))}
    R={i for i,c in enumerate(w) if sum(map(bool,c))==3 and i not in M}
    F=[frozenset(i for i,c in enumerate(w) if c[t]) for t in range(u)]
    E=[frozenset(i for i,c in enumerate(w) if c[t]==-1) for t in range(u)]
    occurrence=defaultdict(list)
    for i,c in enumerate(w):
        occurrence[tuple(t for t,a in enumerate(c) if a)].append(i)
    return M,R,F,E,occurrence
def fmt(F,E):
    return sub(F-E)+'|'+sub(E)
if __name__=='__main__':
    for name,T in allrows():
        M,R,F,E,H=decompose(T)
        print(name,sub(M),sub(R),' '.join(sub(v) for v in H.values() if len(v)>1),' '.join(fmt(f,e) for f,e in zip(F,E)))
