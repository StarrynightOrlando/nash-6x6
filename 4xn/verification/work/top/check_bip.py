"""Independent check of final graph screens for 58. No third-party libraries."""
from itertools import combinations
from collections import Counter
import sys
def verify(F,N=58):
 n=len(F)
 assert n>=N and n==len(set(F)) and all(f.bit_count()==4 for f in F)
 E={k:set() for k in range(n)}
 for a,b in combinations(range(n),2):
  if (F[a]^F[b]).bit_count()==2:E[a].add(b);E[b].add(a)
 assert all(len(u)==4 for u in E.values())
 cyc=[]
 for a,b in combinations(range(13),2):
  H=frozenset(i for i,f in enumerate(F) if f>>a&f>>b&1)
  if len(H)%2:cyc.append(H)
 cyc.sort(key=len)
 def go(A,Q,k):
  used=set();j=0
  for x in Q:
   if x.isdisjoint(used):
    j+=1
    if j>k:return False
    used.update(x)
  if Q:
   hit=Q[0]
  else:
   colors={};hit=None
   for root in A:
    if root in colors:continue
    colors[root]=True;queue=[root];path={root:{root}}
    for a in queue:
     for b in E[a]&A:
      if b not in colors:
       colors[b]=not colors[a];queue.append(b);path[b]=path[a]|{b}
      elif colors[b]==colors[a]:
       hit=path[a]|path[b];break
     if hit:break
    if hit:break
   if not hit:return True
  if k<=0:return False
  return any(go(A-{i},[w for w in Q if i not in w],k-1) for i in hit)
 return go(set(E),cyc,n-N)
if __name__=='__main__':
 assert __debug__
 for fn in sys.argv[1:]:
  c=0
  for line in open(fn):
   idx,*F=map(int,line.split());assert not verify(F),(idx,F)
   c+=1
  assert c>0
  print(fn,c,'no bipartite subset of size 58',flush=True)
