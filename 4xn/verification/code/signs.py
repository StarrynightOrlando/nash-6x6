from itertools import combinations as choose,product
from pathlib import Path
from functools import lru_cache
import sys
def candidates(k=17):
 for p in sorted(Path(f'data/screen{k}').glob('*.res')):
  for l in p.open():
   a,b,c,*D,t=l.split()
   F=list(map(int,D))
   yield int(b),F,[f for i,f in enumerate(F) if (int(c)>>i)&1],t
V=range(11)
def bits(f):return tuple(i for i in V if f>>i&1)
@lru_cache(None)
def gen(r):
 sub={x:i+1 for i,x in enumerate(choose(V,r))}
 def sig(x):
  return (-1)**sum(a>b for a,b in choose(x,2))*sub[tuple(sorted(x))]
 G=[]
 for x in choose(V,r-2):
  for a,b,c,d in choose([p for p in V if p not in x],4):
   G.append((sig(x+(a,b)),sig(x+(c,d)),-sig(x+(a,c)),sig(x+(b,d)),sig(x+(a,d)),sig(x+(b,c))))
 return sub,sig,G
def axioms(r):
 for g in gen(r)[2]:
  for s in product((-1,1),repeat=3):
   for p in [-1,1]:
    yield [v for i in range(3) for v in [g[2*i]*s[i],g[2*i+1]*p*s[i]]]
def polar(F):
 sub,ch,G=gen(5)
 for f in F:
  z=[ch(bits(f)+(i,)) for i in V if f>>i&1==0]
  for a,b in zip(z,z[1:]+z[:1]):yield [-a,b]
def diag():
 from pysat.solvers import Solver
 from collections import Counter
 P=Solver(name='cadical195',bootstrap_with=axioms(5))
 Q=Solver(name='cadical195',bootstrap_with=axioms(3))
 seen={};cnt=Counter()
 with open('data/remaining.txt','w') as out:
  for h,(b,F,S,t) in enumerate(candidates()):
   if tuple(F) not in seen:
    z=1000+h
    for c in polar(F):P.add_clause([-z]+c)
    ok=P.solve(assumptions=[z])
    P.add_clause([-z])
    seen[tuple(F)]=ok
   else:ok=seen[tuple(F)]
   ok2=Q.solve(assumptions=[i if c=='+' else -i for i,c in enumerate(t,1) if c!='?'])
   cnt[ok,ok2,len(F)]+=1
   if ok and ok2:print(h,file=out,flush=True)
 print(len(seen),cnt)
if __name__=='__main__':diag()
