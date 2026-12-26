"""Reduce marked disk candidates up to automorphisms of the whole boundary."""
from collections import defaultdict, Counter
from itertools import combinations as C, permutations as P
from pathlib import Path
import sys
def bits(x):
 return [i for i in range(12) if x>>i&1]
def flag_map(order,L):
 T=set(L)
 a=list(order)
 for x in a:
  for y in a:
   if x==y:continue
   w=[f^(x|y) for f in T if f&(x|y)==(x|y)]
   if len(w)!=2: continue
   if w[0] in a and w[1] not in a:a.append(w[1])
   if w[1] in a and w[0] not in a:a.append(w[0])
 # A deterministic continuation scanning the labels assigned so far.
 while len(a)<max(v.bit_length() for v in L):
  k=len(a)
  for x,y in C(a,2):
   w=[f^(x|y) for f in T if f&(x|y)==(x|y)]
   if len(w)==2:
    if w[0] in a and w[1] not in a:a.append(w[1])
    if w[1] in a and w[0] not in a:a.append(w[0])
  assert len(a)>k
 return a
def morph(L):
 out=[];ref=flag_map([1<<j for j in bits(L[0])],L)
 for v in L:
  for o in P([1<<j for j in bits(v)]):
   a=flag_map(o,L);psi=dict(zip(ref,a))
   def tr(x):return sum(psi[1<<i] for i in bits(x))
   if set(map(tr,L))==set(L):out.append([tr(x) for x in range(1<<len(a))])
 return out
def ball(T,L,inside):
 counts=Counter(x^(1<<i) for x in T for i in bits(x))
 assert {k for k,v in counts.items() if v==1}==set(L)
 assert all(v in (1,2) for v in counts.values())
 def conn(G,k):
  start=next(iter(G))
  seen={start};todo=[start]
  for x in todo:
   for y in G:
    if y not in seen and (x&y).bit_count()==k:todo.append(y);seen.add(y)
  return len(seen)==len(G)
 # A partition of an interior star could break coverage when matching.
 if not conn(T,3):return False
 for i in range(max(t.bit_length() for t in T)):
  if not conn([x for x in T if x>>i&1],3):return False
  for j in range(i):
   e=(1<<i)|(1<<j)
   Y=[x for x in T if x&e==e]
   if Y and not conn(Y,3):return False
 return True
def build():
 Ls={i:tuple(map(int,l.split()[1:])) for i,l in enumerate(open('tmp/spheres.out'),1)}
 A={i:morph(L) for i,L in Ls.items()}
 seen=set();tot=Counter();c=Counter();counts=Counter()
 with open('tmp/unique.txt','w') as f:
  for l in open('tmp/fills.out'):
   i,d,k,*v=map(int,l.split());edges=v[:k];T=v[k:];L=Ls[i]
   assert len(T)==d-3+k
   if (i,tuple(sorted(T))) in seen:continue
   orb={tuple(sorted(p[x] for x in T)) for p in A[i]}
   seen.update((i,o) for o in orb)
   if not ball(T,L,edges):continue
   orbsize=len(orb)
   assert len(A[i])%orbsize==0
   aut=len(A[i])//orbsize
   print(i,d,k,aut,*sorted(edges),*sorted(T),file=f)
   c[k+12-d,k]+=1
   counts[i,k]+=1
   lens=tuple(sorted(sum(e&t==e for t in T) for e in edges))
   tot[k+12-d,k,lens]+=1
 print('by (s-r,a)',sorted(c.items()))
 print('by (sphere,a)',sorted(counts.items()))
 print('star lengths up to 3',[(key,x) for key,x in sorted(tot.items()) if key[0]<=3])
if __name__=='__main__':build()
