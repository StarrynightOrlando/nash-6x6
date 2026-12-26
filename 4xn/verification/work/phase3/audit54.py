"""Independent rank-three audit of stored graph-screen survivors.
Uses work/induction/z0/audit.py to re-enumerate the induced bipartite
subsets and checks all Grassmann-Pluecker clauses, without the additional
plane implications from o13. From work/phase3: py -B audit54.py ...
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'induction/z0'))
from audit import enumerate_sets,clauses,Minisat22
def main():
 tags=sys.argv[1:]or ['cfinal6','cfinal7','tree31','uni31','uni30','dcir3','twin54','PT54','s451','uni40','tree41','uni41','double40','triple40']
 T=U=0
 with Minisat22(bootstrap_with=clauses())as solver:
  for tag in tags:
   p=Path(tag)
   if not p.exists():p=Path('tmp/'+tag+'.pass')
   if not p.exists():p=Path(__file__).resolve().parents[2]/'records/phase3/graph54'/p.name
   n=v=0
   for line in p.open():
    i,k,*F=map(int,line.split());assert i==13 and 54<=len(F)<=65
    A=enumerate_sets(F,54);assert A
    for t in A:
     assert not solver.solve(assumptions=[300+x for j,x in enumerate(F) if t>>j&1]),(tag,k,t)
    n+=1;v+=len(A)
   print(tag,n,v,'No rank-three assignment',flush=True)
   T+=n;U+=v
 print('TOTAL',T,U,flush=True)
if __name__=='__main__':
 assert __debug__
 main()
