"""Eight-edge certificate for the long universal path bound.
Replay needs only Python and the project's compiled tmp/rup.exe.
--generate uses the existing local PySAT installation to recreate the certificate.
"""
from pathlib import Path
from itertools import combinations, product
import sys
import gzip
import shutil
import tempfile
import subprocess as sp

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
TABLE=HERE/'path8_masks.txt'
PROOF=HERE/'path8.rup.gz'
POINTS=range(9)
POSITIONS=tuple((a,b) for a,b in combinations(range(8),2) if b-a>1)
assert len(POSITIONS)==21

def instance():
    triples={x:i+1 for i,x in enumerate(combinations(POINTS,3))}
    def chi(*a):
        return (-1)**sum(x>y for x,y in combinations(a,2))*triples[tuple(sorted(a))]
    clauses=[[1]]
    for x in POINTS:
        for a,b,c,d in combinations([z for z in POINTS if z!=x],4):
            gp=[(chi(x,a,b),chi(x,c,d)),(-chi(x,a,c),chi(x,b,d)),(chi(x,a,d),chi(x,b,c))]
            for signs in product([-1,1],repeat=3):
                for p in [-1,1]:
                    clauses.append([v for (u,y),z in zip(gp,signs) for v in (u*z,y*z*p)])
    marks=[]
    for j,(a,b) in enumerate(POSITIONS):
        f=[a,a+1,b,b+1]
        co=[(-1)**t*chi(*(f[:t]+f[t+1:])) for t in range(4)]
        y=len(triples)+1+j
        marks.append(y)
        for u,v in zip(co,co[1:]+co[:1]):
            clauses.append([-y,-u,v])
        if b==a+2:
            u,v=co[1:3]
            clauses.extend([[y,-u,-v],[y,u,v]])
    return marks,clauses

def cover(marks,masks):
    return [[v for i,v in enumerate(marks) if mask>>i&1] for mask in masks]

def generate():
    sys.path.insert(0,str(ROOT/'tmp'/'lib'))
    from pysat.solvers import Solver
    marks,clauses=instance()
    masks=[]
    with Solver(name='g4',bootstrap_with=clauses) as solver:
        while solver.solve():
            model=set(solver.get_model())
            selected=[v for v in marks if v in model]
            for v in marks:
                if v not in selected and solver.solve([*selected,v]):
                    selected.append(v)
            mask=sum(1<<j for j,v in enumerate(marks) if v not in selected)
            solver.add_clause(cover(marks,[mask])[0])
            masks.append(mask)
    masks.sort()
    TABLE.write_text(''.join(f'{x}\n' for x in masks),encoding='ascii')
    with Solver(name='g3',bootstrap_with=clauses+cover(marks,masks),with_proof=True) as solver:
        if solver.solve():raise RuntimeError('missing pattern')
        with gzip.open(PROOF,'wt',encoding='ascii',newline='\n') as dst:
            for line in solver.get_proof():
                if not line.startswith('d'):print(line,file=dst)

def check():
    marks,clauses=instance()
    masks=list(map(int,TABLE.read_text().split()))
    assert masks==sorted(set(masks)) and all(0<x<1<<21 for x in masks)
    clauses+=cover(marks,masks)
    print('certified patterns to check',len(masks),'clauses',len(clauses),flush=True)
    with tempfile.TemporaryDirectory(dir=HERE) as tmp:
        a,b=Path(tmp)/'path.cnf',Path(tmp)/'path.rup'
        with a.open('w',encoding='ascii',newline='\n') as out:
            print('p cnf',max(marks),len(clauses),file=out)
            for c in clauses:print(*c,0,file=out)
        with gzip.open(PROOF,'rb') as src,b.open('wb') as dst:
            shutil.copyfileobj(src,dst)
        sp.run([ROOT/'tmp'/'rup.exe',a,b],check=True)
    return masks

def advance(states,patterns):
    # A mask for (i,j) uses bit 8*i+j. The current row is i=0.
    # Dropping this row and shifting by 9 subtracts one from both indices.
    options={}
    for s,cost in states.items():
        tail=s>>9
        head=s&255
        for first,rest in patterns:
            later=tail|rest
            z=cost+(head|first).bit_count()
            if z<options.get(later,10**9):
                options[later]=z
    # More obligations with at least the same paid cost are dominated.
    frontier={}
    for s,cost in sorted(options.items(), key=lambda p:(p[1],p[0].bit_count())):
        if not any((old&s)==old for old in frontier):
            frontier[s]=cost
    return frontier

def prove(masks,cutoff=7):
    patterns=[]
    for q in masks:
        p=sum(1<<(8*i+j) for k,(i,j) in enumerate(POSITIONS) if q>>k&1 and j-i<=cutoff)
        patterns.append((p&255,p>>9))
    states={0:0}
    history={}
    for length in range(8,41):
        states=advance(states,patterns)
        optimum=min(cost+remaining.bit_count() for remaining,cost in states.items())
        print('edges',length,'states',len(states),'minimum',optimum,flush=True)
        assert optimum>=3*length//2-5
        if length-2 in history and {s:c+3 for s,c in history[length-2].items()}==states:
            print('PASS every length >= 8 by two-step translation at',length-2,length)
            return
        history[length]=states
    raise RuntimeError('repeat not found')

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    if '--generate' in sys.argv:generate()
    prove(check(),6 if '--short' in sys.argv else 7)

