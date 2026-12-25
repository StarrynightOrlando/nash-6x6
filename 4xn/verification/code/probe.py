"""Exploratory, necessary conditions on a fixed first side. No game maximum is inferred from a SAT model."""
from itertools import combinations as sub,product
from pysat.solvers import Solver
from pysat.card import CardEnc
import math,sys,json,time
def cyclic(m):
 return [tuple(sorted({i,j,(i+1)%m,(j+1)%m})) for i,j in sub(range(m),2) if (j-i) not in (1,m-1)]
def constraints(F,m,k,gp):
 T={t:i+1 for i,t in enumerate(sub(range(m),3))}
 def ch(*args):
  return (-1)**sum(a>b for a,b in sub(args,2))*T[tuple(sorted(args))]
 C=[[1]]
 nv=len(T)
 X=[]
 for f in F:
  nv+=1
  X.append(nv)
  R=[(-1)**i*ch(*f[:i],*f[i+1:]) for i in range(4)]
  for a,b in zip(R,R[1:]+R[:1]):C.append([-nv,-a,b])
 for i,j in sub(range(len(F)),2):
  if len(set(F[i])&set(F[j]))==3:
   pass
 card=CardEnc.atleast(X,k,top_id=nv,encoding=1)
 C+=card.clauses
 if gp:
  for i in range(m):
   for a,b,c,d in sub([x for x in range(m) if x!=i],4):
    pairs=[(ch(i,a,b),ch(i,c,d)),(-ch(i,a,c),ch(i,b,d)),(ch(i,a,d),ch(i,b,c))]
    for signs in product([-1,1],repeat=3):
     for pol in [-1,1]:
      C.append([lit for (p,q),s in zip(pairs,signs) for lit in (s*p,pol*s*q)])
 return C,T,X
def solve(F,m,k,gp):
 C,T,X=constraints(F,m,k,gp)
 with Solver(name='cadical195',bootstrap_with=C) as s:
  if s.solve():
   sol=set(s.get_model())
   return {'selected':[f for f,x in zip(F,X) if x in sol],'chi':[i if i in sol else -i for i in T.values()]}
def main(m,k):
 F=cyclic(m)
 for gp in [0,1]:
  t=time.time(); z=solve(F,m,k,gp); print(m,k,gp,bool(z),round(time.time()-t,3),flush=True)
  if z:
   with open(f'data/probe{m}_{k}_{gp}.json','w') as out:json.dump(z,out)
if __name__=='__main__':main(*map(int,sys.argv[1:]))
