"""Independent audit of the saved graph families.
Requires the optional local python-sat installation. No files are modified.
"""
from functools import lru_cache
from pathlib import Path
from itertools import combinations as C,product
from collections import Counter
import sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[2]/'tmp'/'lib'))
from pysat.solvers import Minisat22

def bits(x):
 while x:yield x&-x;x&=x-1

def enumerate_sets(F,goal):
 n=len(F);adj=[set() for _ in F]
 for i,j in C(range(n),2):
  if (F[i]&F[j]).bit_count()==3:
   adj[i].add(j);adj[j].add(i)
 assert all(len(s)==4 for s in adj)
 odd=[]
 for x,y in C(range(13),2):
  e=(1<<x)|(1<<y)
  v=sum(1<<j for j,t in enumerate(F) if t&e==e)
  if v.bit_count()%2:odd.append(v)
 odd.sort(key=int.bit_count)
 out=set();seen=set()
 def visit(A):
  if A in seen:return
  seen.add(A)
  slack=A.bit_count()-goal
  pick=0;pack=0
  for s in odd:
   if s&A==s and not s&pack:
    if slack==0:return
    if not pick:pick=s
    slack-=1;pack|=s
  if not pick:
   color={};path={}
   for t in bits(A):
    i=t.bit_length()-1
    if i in color:continue
    q=[i];color[i]=1;path[i]=t
    for v in q:
     for u in adj[v]:
      if not ((1<<u)&A):continue
      if u not in color:
       color[u]=-color[v];path[u]=path[v]|(1<<u);q.append(u)
      elif color[u]==color[v]:
       pick=path[u]|path[v];break
     if pick:break
    if pick:break
   if not pick:
    for ex in C(bits(A),A.bit_count()-goal):out.add(A^sum(ex))
    return
   if not slack:return
  for f in bits(pick):visit(A^f)
 visit((1<<n)-1)
 return out

def clauses():
 vals={t:i+1 for i,t in enumerate(C(range(13),3))}
 def sign(*t):
  return vals[tuple(sorted(t))]*(-1)**sum(x>y for x,y in C(t,2))
 yield [1]
 for k in range(13):
  for a,b,c,d in C([i for i in range(13) if i!=k],4):
   v=[sign(k,a,b),sign(k,a,c),sign(k,a,d)]
   w=[sign(k,c,d),-sign(k,b,d),sign(k,b,c)]
   for pol in [-1,1]:
    for mask in product([-1,1],repeat=3):
     yield [x*h for x,h in zip(v,mask)]+[x*h*pol for x,h in zip(w,mask)]
 for f in C(range(13),4):
  m=sum(1<<i for i in f)
  z=[(-1)**j*vals[t] for j,t in enumerate(C(f,3))]
  for a,b in zip(z,z[1:]+z[:1]):yield [-(300+m),-a,b]

if __name__=='__main__':
 assert __debug__
 with Minisat22(bootstrap_with=clauses()) as solver:
  records=subsets=0
  for tag in ['m1','m2','m3','a2','a3']:
   n=r=0
   for line in (HERE/'records'/(tag+'.pass')).read_text().splitlines():
    a,b,*F=map(int,line.split());assert len(F)==61
    T=enumerate_sets(F,54);assert T
    r+=1;n+=len(T)
    for t in T:
     if solver.solve(assumptions=[300+x for k,x in enumerate(F) if t>>k&1]):
      raise AssertionError((tag,b,t))
   print(tag,r,n,'SAT survivors 0',flush=True)
   records+=r;subsets+=n
  assert (records,subsets)==(1022,3809)
