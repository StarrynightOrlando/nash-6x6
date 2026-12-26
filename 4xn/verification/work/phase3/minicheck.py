"""Independent RUP diagnostic using only incremental MiniSat unit propagation.
This never calls solve(), nor does it rely on the C checker's memory or parser.
Usage py -B work/phase3/minicheck.py (python-sat installed in tmp/lib)."""
from pathlib import Path
import sys,gzip
root=Path(__file__).resolve().parents[2]
sys.path[:0]=[str(root/'tmp/lib'),str(root/'code'),str(root/'work/geometric')]
from pysat.solvers import Minisat22
from odd_sat import instance
import long_path as lp

def check(n,clauses,p):
 count=0;closed=False;empty=False;first=None
 with Minisat22() as s:
  for c in clauses:
   assert all(1<=abs(x)<=n for x in c)
   if not s.add_clause(c,no_return=False):closed=True
  with gzip.open(p,"rt") as lines:
   for row in lines:
    count+=1
    tokens=list(map(int,row.split()))
    assert tokens[-1]==0
    add=tokens[:-1]
    assert all(1<=abs(x)<=n for x in add)
    if not closed:
     status,_=s.propagate(assumptions=[-x for x in add])
     assert not status,(p,count,add)
     if not s.add_clause(add,no_return=False):closed=True;first=count
    empty |= not add
 assert closed and empty
 print(p.name,len(clauses),count,'first base contradiction',first,flush=True)
if __name__=='__main__':
 assert __debug__
 for m,k,h in [(7,10,3),(9,20,3),(11,34,3),(13,52,0),(13,52,1),(13,52,3),(15,74,0)]:
  n,C,X=instance(m,k,h)
  path=(root/'data' if m>=13 else lp.HERE)/f'odd_{m}_{k}_{h}.rup.gz'
  check(n,C,path)
 m,C=lp.instance()
 check(max(m),C+lp.cover(m,list(map(int,lp.TABLE.read_text().split()))),lp.PROOF)
 print('PASS auxiliary independent check')
