"""Model for a cyclic first side, possibly modified on disjoint three-stars."""
from itertools import combinations as sub,product
import sys,time,gzip
from pathlib import Path
def instance(m,goal,mode):
 # 0 cyclic, 1 an individual flip, 2 arbitrary disjoint stars, 3 as 2 but a flip required at 0
 V=range(m)
 cycles=[tuple(sorted({i,j,(i+1)%m,(j+1)%m})) for i,j in sub(V,2) if j-i not in (1,m-1)]
 f0=cycles[:]
 old=[];new=[]
 for i in V:
  W=[(i+j)%m for j in V[:5]]
  a=[tuple(sorted(set(W)-{v})) for v in W]
  old.append(a[::2]);new.append(a[1::2])
  assert set(old[-1])=={f for f in cycles if W[1] in f and W[3] in f}
 if mode==1:f0=[f for f in f0 if f not in old[0]]+new[0]
 T={x:i+1 for i,x in enumerate(sub(V,3))}
 def chi(*args):
  return (-1)**sum(a>b for a,b in sub(args,2))*T[tuple(sorted(args))]
 C=[[1]]
 def var():var.v+=1;return var.v
 var.v=len(T)
 X={f:var() for f in f0}
 if mode>=2:
  L=[var() for i in V]
  if mode==3:C.append([L[0]])
  for i in V:
   C.append([-L[i],-L[(i+1)%m]])
   for f in old[i]:C.append([-L[i],-X[f]])
   for f in new[i]:
    assert f not in X
    X[f]=var();C.append([L[i],-X[f]])
 for f,y in X.items():
  r=[(-1)**j*chi(*(f[:j]+f[j+1:])) for j in range(4)]
  for a,b in zip(r,r[1:]+r[:1]):C.append([-y,-a,b])
 # At most len(X)-goal false indicators. Entry (i,j) tracks at least j
 # misses among the first i. Omit counts that cannot reach overflow.
 A=list(X.values());k=len(A)-goal
 assert k>=1
 H={(i,j):var() for i in range(1,len(A)) for j in range(1,k+1) if j<=i and i-j<goal}
 for i,x in enumerate(A,1):
  for j in range(1,k+2):
   if (i,j) not in H and j<=k:continue
   target=[] if j>k else [H[i,j]]
   if (i-1,j) in H:C.append([-H[i-1,j]]+target)
   if j==1:C.append([x]+target)
   elif (i-1,j-1) in H:C.append([x,-H[i-1,j-1]]+target)
 for i in V:
  for a,b,c,d in sub([j for j in V if j!=i],4):
   G=[(chi(i,a,b),chi(i,c,d)),(-chi(i,a,c),chi(i,b,d)),(chi(i,a,d),chi(i,b,c))]
   for s in product([-1,1],repeat=3):
    for p in [-1,1]:C.append([v for (a,b),z in zip(G,s) for v in (a*z,b*z*p)])
 return var.v,C,X
def name(m,k,mode):return f'odd_{m}_{k}_{mode}'
def run(m,k,mode,make):
 key=name(m,k,mode)
 n,C,X=instance(m,k,mode)
 with open(f'tmp/{key}.cnf','w') as f:
  print('p cnf',n,len(C),file=f)
  for c in C:print(*c,0,file=f)
 if make:
  from pysat.solvers import Solver
  t=time.time()
  with Solver(name='g4',bootstrap_with=C,with_proof=True) as s:
   ok=s.solve()
   print(key,ok,time.time()-t,flush=True)
   if ok:print([f for f,x in X.items() if x in set(s.get_model())])
   else:
    with gzip.open(f'data/{key}.rup.gz','wt',encoding='ascii',newline='\n') as out:
     for l in s.get_proof():
      if not l.startswith('d'):print(l,file=out)
 else:
  import subprocess,shutil
  with gzip.open(f'data/{key}.rup.gz','rb') as s,open(f'tmp/{key}.rup','wb') as f:shutil.copyfileobj(s,f)
  subprocess.run(['tmp/rup.exe',f'tmp/{key}.cnf',f'tmp/{key}.rup'],check=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
