"""Visible patches by a line shelling. Each step adds one vertex or closes one edge.
Canonicalize the patch modulo the dihedral group of the cyclic base."""
from itertools import combinations
from functools import lru_cache
from collections import Counter
from pathlib import Path
def bit(a):
 x=0
 for i in a:x|=1<<i
 return x
def ones(x):
 while x:
  b=x&-x;yield b.bit_length()-1;x-=b
V=range(12)
F=sorted({bit([i,j,(i+1)%12,(j+1)%12]) for i,j in combinations(V,2) if j-i not in (1,11)})
adj=[bit(j for j,g in enumerate(F) if (f&g).bit_count()==3) for f in F]
es=[bit(i for i,f in enumerate(F) if e&f==e) for e in range(4096)]
moves=[[F.index(bit((a*t+c)%12 for a in ones(f))) for f in F] for t in (1,-1) for c in V]
@lru_cache(None)
def tab(q,bits):
 return tuple(bit(p[i+q*9] for i in ones(bits)) for p in moves)
def norm(A):
 return min(map(sum,zip(*(tab(i,(A>>(9*i))&511) for i in range(6) if A>>(9*i)&511))))
def generate(maxloss=13):
 current={norm(1<<i) for i in range(54)};k=0
 while current:
  more=set();count=Counter()
  for A in sorted(current):
   front=u=0
   for j in ones(A):front|=adj[j];u|=F[j]
   d=u.bit_count()
   a=A.bit_count()-d+3
   count[a]+=1
   if 12-d+a<=maxloss:
    H=[(F[j]&F[i])|4096 for j in ones(A) for i in ones(adj[j]&~A)]
    assert len(H)==2*d-4
    final=[f for j,f in enumerate(F) if not (A>>j&1)]+H
    k+=1
    yield k,A,d,a,final
   for j in ones(front&~A):
    glue=adj[j]&A
    if glue.bit_count()==1:
     if F[j]&~u:more.add(norm(A|1<<j))
    elif glue.bit_count()==2 and a<maxloss:
     i,h=ones(glue)
     # The segment joining the two vertices opposite the glued triangles
     # must be new. Everything else is contained in the gluing disk.
     diag=F[j]&~(F[i]&F[h])
     if not (A&es[diag]):more.add(norm(A|1<<j))
  print('size',next(iter(current)).bit_count(),len(current),k,sorted(count.items()),flush=True)
  current=more
if __name__=='__main__':
 with open('tmp/visible.txt','w') as g,open('tmp/ids.txt','w') as h:
  for k,A,d,a,X in generate():
   print(k,*X,file=g)
   print(k,A,d,a,file=h)

if __name__=='__main__':assert k==100898
