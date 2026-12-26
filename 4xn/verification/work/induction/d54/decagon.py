"""All abstract triangulations of a labelled decagon and their flips."""
from functools import lru_cache
from itertools import combinations as C
@lru_cache(None)
def triang(a,b):
 if a+1==b:return ((),)
 return tuple(tuple(sorted(L+R+((a,k,b),))) for k in range(a+1,b) for L in triang(a,k) for R in triang(k,b))
N=10
T=triang(0,N-1)
def reps():
 for i,t in enumerate(T):
  u=min(tuple(sorted(tuple(sorted((s*j+c)%N for j in f)) for f in t)) for s in (-1,1) for c in range(N))
  if u==t:yield i
def make(path):
 idx={t:i for i,t in enumerate(T)}
 pairs=[p for p in C(range(N),2) if 1<p[1]-p[0]<N-1]
 starts=set(reps())
 with open(path,'w',encoding='ascii') as f:
  for i,t in enumerate(T):
   print(int(i in starts), *(sum(1<<j for j in g) for g in t),file=f)
   for e,p in enumerate(pairs):
    around=[g for g in t if set(p)<=set(g)]
    if not around:continue
    U=sorted(set.union(*map(set,around)))
    new=tuple(x for x in C(U,3) if x not in around)
    next_t=tuple(sorted((set(t)-set(around))|set(new)))
    q=sorted(set(U)-set(p))
    print(e,pairs.index(tuple(q)),idx[next_t],sum(1<<x for x in U),file=f)
