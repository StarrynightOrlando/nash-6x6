"""A uniform obstruction to proving the odd formula by balanced graph bounds alone."""
from itertools import combinations
def family(r):
 m=2*r+1
 D={}
 def put(i,d,c):
  f=frozenset(x%m for x in (i,i+1,i+d,i+d+1))
  assert len(f)==4 and f not in D
  D[f]=c
 for j in range(0,r,2):
  put(j,2,0);put(2*r-1-j,2,1)
 for d in range(3,r+1):
  t=d//2
  for j in range(r):
   put(1-t+j,d,0) if d%2==0 else put(-t+j,d,1)
   put(1-t+r+j,d,1) if d%2==0 else put(-t+r+1+j,d,0)
 return D
if __name__=='__main__':
 for r in range(3,101):
  D=family(r); seen=set()
  for f,c in D.items():
   for g in combinations(sorted(f),3):
    assert (g,c) not in seen,(r,f,g,c)
    seen.add((g,c))
  assert sum(D.values())*2==len(D)==2*r*(r-2)+2*((r+1)//2)
  if r<=10:print(2*r+1,len(D),2*(r-1)**2)
 print('verified through m=201')
