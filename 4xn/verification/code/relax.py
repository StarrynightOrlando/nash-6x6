from itertools import combinations as choose
from pathlib import Path
import json,sys

def make(m,k):
 from probe import cyclic
 from pysat.solvers import Solver
 from pysat.card import CardEnc
 F=cyclic(m)
 n=len(F); cls=[]
 for a,b in choose(range(n),2):
  if len(set(F[a])&set(F[b]))==3:
   for h in [0,n]:cls.append([-a-1-h,-b-1-h])
 cls.extend([[-a-1,-a-1-n] for a in range(n)])
 nv=2*n
 for h in [0,n]:
  c=CardEnc.equals(list(range(1+h,n+1+h)),bound=k,top_id=nv)
  cls.extend(c.clauses);nv=c.nv
 with Solver(name='cadical195',bootstrap_with=cls) as s:
  assert s.solve()
  model=set(s.get_model())
  return [[f for i,f in enumerate(F) if (i+1+h) in model] for h in [0,n]]
def verify(m,k,L):
 # Verify independently by evaluating the moment-curve supporting polynomial.
 import math
 assert len(L)==2 and all(len(x)==k for x in L)
 assert len(set(tuple(sorted(f)) for x in L for f in x))==2*k
 for x in L:
  for f in x:
   assert len(set(f))==len(f)==4 and set(f)<=set(range(m))
   signs=[math.prod(i-j for j in f) for i in range(m) if i not in f]
   assert min(signs)>0 or max(signs)<0
  for a,b in choose(x,2): assert len(set(a)&set(b))<=2
 assert max(sum(set(f)<=set(w) for x in L for f in x) for w in choose(range(m),5))<=2
 print('verified m =',m,'balanced',k,'+',k)
if __name__=='__main__':
 for m,k in [(9,10),(11,18),(13,27),(15,39),(17,52)]:
  fn=Path(f'data/colors{m}.json')
  if 'make' in sys.argv:fn.write_text(json.dumps(make(m,k)))
  verify(m,k,json.loads(fn.read_text()))
