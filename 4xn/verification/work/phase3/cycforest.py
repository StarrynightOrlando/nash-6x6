"""Cores on three pairwise adjacent, full-projection vertices.
Rows describe the three incident cycle links (with the third distinguished
label removed if present). The non-core labels can be permuted afterwards.
"""
from functools import lru_cache
from collections import defaultdict, Counter
from itertools import product, permutations,combinations
import math
def read():
 R=defaultdict(list)
 for row in open('tmp/rooted.txt'):
  i,t,p,q,r,d,*data=map(int,row.split())
  R[(t,tuple(data[:p]),tuple(data[p:p+q]))].append((i,r,d,tuple(data[p+q:])))
 return R
@lru_cache(None)
def tour(c,t):
 if t:return c,c[::-1]
 return tuple(w[i:]+w[:i] for w in (c,c[::-1]) for i in range(len(c)))
@lru_cache(180000)
def key(t,a,b):
 best=[None]
 for X in tour(a,t):
  m={p:i for i,p in enumerate(X)}
  for Y in tour(b,t):
   n=m.copy();C=tuple(n.setdefault(p,len(n)) for p in Y)
   if best[0] is None or C<best[0]:best[0]=C
 return t,tuple(range(len(a))),best[0]
@lru_cache(150000)
def normalize(t,a,b,c):
 """Fix the three pairwise degrees in increasing order and come back
    with one canonical representative under remaining color symmetries."""
 best=None
 for x,y,z in permutations((a,b,c)):
  if len(x)>len(y) or len(y)>len(z):continue
  # The first pair can always be taken canonically.
  _,u,v=key(t,x,y)
  for X in tour(x,t):
   M={p:i for i,p in enumerate(X)}
   for Y in tour(y,t):
    n=M.copy()
    if tuple(n.setdefault(p,len(n))for p in Y)!=v:continue
    for Z in tour(z,t):
     A=n.copy();w=tuple(A.setdefault(p,len(A))for p in Z)
     code=(t,u,v,w)
     if best is None or code<best:best=code
 return best
def cores(R):
 grouped=defaultdict(list)
 for t,a,b in R:
  if len(a)<=len(b):grouped[(t,len(a))].append((a,b))
 seen=set()
 for (t,k),pairs in sorted(grouped.items()):
  for (a,b),(_,c) in product(pairs,repeat=2):
   if len(b)>len(c):continue
   n=max(b+a)+1;p=max(c+a)+1
   for A in tour(a,t):
    for used in range(max(0,p+n-k-10),min(n-k,p-k)+1):
     for slots in combinations(range(k,p),used):
      for values in permutations(range(k,n),used):
       m=dict(enumerate(A));m.update(dict(zip(slots,values)))
       h=n
       for j in range(k,p):
        if j not in m:m[j]=h;h+=1
       C=tuple(m[x]for x in c)
       if t and {b[0],b[-1]}!={C[0],C[-1]}:continue
       if key(t,b,C) not in R:continue
       v=normalize(t,a,b,C)
       if v in seen:continue
       seen.add(v);yield v
@lru_cache(None)
def weighted(t,a,b):
 idx=key(t,a,b);_,x,y=idx
 factor=0
 for A,B in product(tour(a,t),tour(b,t)):
  w={}
  if tuple(w.setdefault(p,len(w))for p in A)!=x:continue
  if tuple(w.setdefault(p,len(w))for p in B)!=y:continue
  factor+=1
 return factor*sum(math.perm(10-r,d-r)for i,r,d,f in R[idx])
if __name__=='__main__':
 R=read();ctr=Counter();sums=Counter();n=0
 with open('tmp/cores.txt','w') as f:
  for t,a,b,c in cores(R):
   k,l,h=[len(u)+t for u in (a,b,c)];n+=1
   g=t,k,l,h;u=max(a+b+c)+1
   nums=[weighted(t,p,q) for p,q in ((a,b),(a,c),(b,c))]
   ctr[g]+=1;sums[g]+=math.prod(nums)//math.factorial(10-u)
   print(t,len(a),len(b),len(c),u,*a,*b,*c,*nums,file=f,flush=True)
 print(n,ctr,sums,flush=True)
