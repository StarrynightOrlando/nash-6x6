"""Two distinguished vertices of each even vertex link on up to 12 labels.
An ordered pair of cycles is recorded up to simultaneous label permutation.
The distinguished positions have local labels 10 and 11. Other positions are
numbered in the order they appear on the two cycles and then arbitrarily.
"""
from functools import lru_cache
from collections import Counter,defaultdict
from itertools import product,permutations,combinations
from canon import bits
from pathlib import Path
import math
def rot(x,i):return x[i:]+x[:i]
def tours(c,t):
 if t:
  assert -1 in c
  p=rot(c,c.index(-1))[1:]
  yield p
  yield p[::-1]
 else:
  for a in c,c[::-1]:
   for i in range(len(c)):yield rot(a,i)
def cycle(L,x,y):
 adj=defaultdict(list)
 for f in L:
  if x in f:
   a,b=[i if i!=y else -1 for i in f if i!=x]
   adj[a].append(b);adj[b].append(a)
 assert all(len(q)==2 for q in adj.values())
 r=[min(adj)]
 while len(r)<len(adj):
  r.append(next(v for v in adj[r[-1]] if v not in r))
 assert r[0] in adj[r[-1]]
 return tuple(r)
def first(c,d):
 W={}
 lab=lambda p:W.setdefault(p,len(W))
 return tuple(map(lab,c)),tuple(map(lab,d)),W
def shape(L,x,y):
 c=cycle(L,x,y);d=cycle(L,y,x);t=int(-1 in c)
 assert t==int(-1 in d)
 best=None
 for u,v in product(tours(c,t),tours(d,t)):
  C,D,M=first(u,v);n=len(M)
  for q in range(max(max(f) for f in L)+1):
   if q not in M and q not in (x,y):M[q]=len(M)
  M[x]=10;M[y]=11
  # Return to the projected pair of cycles only.
  graph=tuple(sorted(sum(1<<M[v]for v in f) for f in L))
  key=t,C,D
  if best is None or key<best:
   best=key;opt=[]
  if key==best:opt.append((graph,n,len(M)-2))
 return best,set(opt)
def records():
 groups=defaultdict(set)
 S=[]
 for row in open('tmp/spheres.out'):
  m,*cells=map(int,row.split());S.append([bits(t) for t in cells])
 for i,L in enumerate(S,1):
  d=max(max(f) for f in L)+1
  for x,y in permutations(range(d),2):
   key,opts=shape(L,x,y)
   for g,n,q in opts:
    # Private vertices are numbered n,...,q-1.
    # Canonicalize by the symmetric group on private positions.
    if q==n:code=g
    else:
     possible=[]
     for order in permutations(range(n,q)):
      T=[*range(n),*order,*range(q,12)]
      candidate=tuple(sorted(sum(1<<T[v] for v in bits(f)) for f in g))
      possible.append(candidate)
     code=min(possible)
    groups[key].add((i,n,q,code))
 return groups
def main():
 G=records();print('keys',len(G), 'records',sum(map(len,G.values())),flush=True)
 counts=Counter()
 with open('tmp/rooted.txt','w') as f:
  for key,records0 in sorted(G.items()):
   t,c,d=key
   for i,n,q,graph in sorted(records0):
    counts[t,len(c)+t,len(d)+t,n]+=1
    print(i,t,len(c),len(d),n,q,*c,*d,*graph,file=f)
 print('counts sorted')
 for a,b in sorted(counts.items()):
  if a[1]<=a[2]:print(a,b,flush=True)
if __name__=='__main__':main()
