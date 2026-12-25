"""Extra diagnostic only. A separate clausal rank-three feasibility search.
Unlike orient.c, impose all three-term sign relations in a single solver.
Do not branch on orientations of components. All 34-set assumptions are
checked against a single CNF for the given eleven labels. SAT models are
only necessary conditions for realizability. The main proof is independent
of this program and does not trust this solver's UNSAT answers.
"""
from itertools import combinations,product
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import subprocess,sys,struct,time
from collections import Counter
from functools import lru_cache
from pysat.solvers import Minisat22
D=Path('tmp/alternative')
V=range(11)
def mask(s):return sum(1<<i for i in s)
var={mask(t):i for i,t in enumerate(combinations(V,3),1)}
facet={mask(t):i for i,t in enumerate(combinations(V,4),166)}
def formula():
 clauses=[[1]]
 # Cofactors of a 3x4 matrix must all have the same sign.
 for f,guard in facet.items():
  a,b,c,d=[var[f^(1<<i)] for i in V if f>>i&1]
  for j in [-b,c,-d]:
   clauses.extend([[-guard,-a,j],[-guard,a,-j]])
 # Fix a row p, project the remaining ordered labels modulo p and use
 # Pluecker relations on all four-element subsets in that plane.
 for p in V:
  def det(i,j):
   assert i<j
   return var[mask([p,i,j])]*(-1 if i<p<j else 1)
  for i,j,k,l in combinations([v for v in V if v!=p],4):
   cols=(det(i,j),det(k,l),det(i,k),det(j,l),det(i,l),det(j,k))
   for signs in product([1,-1],repeat=6):
    x,y,z,t,u,v=signs
    if x*y==-z*t==u*v:
     clauses.append([-q*h for q,h in zip(cols,signs)])
 assert len(clauses)==1+330*6+2310*16
 return clauses
@lru_cache(None)
def engine():return Minisat22(bootstrap_with=formula())
def key(src,row,faces,selection):
 return src,row,tuple(sorted(faces)),tuple(sorted(selection))
def run(p):
 bfile=p.with_suffix('.bits')
 with p.open('rb') as h:
  r=subprocess.run(['tmp/alt_shell.exe','0','0','200000',str(bfile)],stdin=h,capture_output=True,check=True)
 buf=bfile.read_bytes();where=0
 result=[];num=0;sol=engine()
 for line in p.open():
  src,row,*F=map(int,line.split());G=[facet[f] for f in F]
  while True:
   a=struct.unpack_from('<Q',buf,where)[0];where+=8
   if not a:break
   num+=1
   assert a.bit_count()==34
   if sol.solve(assumptions=[f for i,f in enumerate(G) if a>>i&1]):
    result.append(key(src,row,F,[f for i,f in enumerate(F) if a>>i&1]))
 assert where==len(buf) and int(r.stderr.split()[-1])==num
 old=set()
 for l in (Path('data/screen17')/p.with_suffix('.res').name).open():
  src,row,b,*F=map(int,l.split()[:-1])
  old.add(key(src,row,F,[f for i,f in enumerate(F) if b>>i&1]))
 extra=set(result)-old;lost=old-set(result)
 print(p.stem,'tested',num,'SAT',len(result),'outside',len(extra),'old only',len(lost),flush=True)
 if extra or lost:(p.with_suffix('.diff')).write_text(str((extra,lost)))
 return num,len(result),len(extra),len(lost)
if __name__=='__main__':
 files=sorted(D.glob('*.txt'),key=lambda x:-x.stat().st_size)
 if len(sys.argv)>1:run(D/(sys.argv[1]+'.txt'))
 else:
  with ProcessPoolExecutor(10) as ex:res=list(ex.map(run,files))
  totals=list(map(sum,zip(*res)))
  print('TOTAL',totals,flush=True)
  assert len(res)==42 and totals==[2387625,461,0,0]
