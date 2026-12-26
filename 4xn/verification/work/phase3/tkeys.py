"""Necessary ordered patterns of the restored edge stars.
Use the same order of the lengths and intersections for each representative.
No tetrahedral pattern excluded based on counts or conjectures."""
from itertools import permutations,combinations
from collections import Counter
import math
def build():
 groups={}
 deg={3:18,4:22,5:7,6:4,7:3,8:2,9:1,10:2}
 for l in open('tmp/unique.txt'):
  i,d,a,aut,*items=map(int,l.split());E,T=items[:a],items[a:]
  stars=[sum(1<<j for j,t in enumerate(T) if t&e==e) for e in E]
  assert all(any(e&t==e for e in E) for t in T)
  n=list(map(int.bit_count,stars))
  pair=[[2*int(bool(A&B))+int(bool(e&f)) for f,B in zip(E,stars)] for e,A in zip(E,stars)]
  tags=[]
  for h,idx in enumerate(permutations(range(a))):
   key=tuple((n[e],*(pair[e][x] for x in idx[:j])) for j,e in enumerate(idx))
   tags.append((key,idx))
  canon=min(tags)[0];g=(a+12-d,a,canon)
  if g in groups:continue
  # Heuristic choice of the order for speed, then use that fixed order.
  def cost(q):
   val=1;score=0
   for r in q[0]:
    val*=deg[r[0]]*math.prod([(.50,.23,.084,.17)[x] for x in r[1:]])
    score+=val
   return score
  key,order=min(tags,key=lambda u:(cost(u),u[0]))
  # Partial order constraints to break symmetries of this pattern.
  # At step j, take the smallest available image of its orbit.
  orbs=[]
  for j in range(a):
   choices={u[j] for k,u in tags if k==key and u[:j]==order[:j]}
   orbs.append({order.index(c) for c in choices})
  rows=[]
  for j,r in enumerate(key):
   low=sum(1<<x for x in range(j) if j in orbs[x])
   rows.append((r[0],sum(q<<(2*t) for t,q in enumerate(r[1:])),low))
  groups[g]=tuple(rows)
 keys=sorted((g[0],g[1],tag) for g,tag in groups.items())
 with open('tmp/words.txt','w') as f:
  for h,a,k in keys:print(h,a,*[x for r in k for x in r],file=f)
 print('patterns',len(keys),Counter((h,a) for h,a,k in keys))
if __name__=='__main__':build()
