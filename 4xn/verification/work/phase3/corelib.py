"""Expand labelled choices of the three stars around one fixed core.
Use canonical pairs only at the two-rooted sphere stage. Map them back
using ONE pair isomorphism: clusters.py kept every tying frame, modulo
permutations only of the private positions, which are tried here.
"""
import sys,math,struct,itertools
from itertools import product, permutations
from collections import defaultdict, Counter
from functools import lru_cache
from cycforest import read,tour,key
from canon import bits
from pathlib import Path
G=read()
ISO={}
for row in open('tmp/isom.txt'):
 i,m,*data=map(int,row.split())
 assert data[m]==len(data[m+1:])
 ISO[(i,tuple(data[:m]))]=tuple(data[m+1:])
cores=[]
for line in open('tmp/cores.txt'):
 t,a,b,c,n,*w=map(int,line.split())
 cores.append((t,n,tuple(w[:a]),tuple(w[a:a+b]),tuple(w[a+b:-3])))
def pairmap(t,a,b):
 k=key(t,a,b)
 for A in tour(a,t):
  for B in tour(b,t):
   T={}
   if tuple(T.setdefault(p,len(T)) for p in A)!=k[1]:continue
   if tuple(T.setdefault(p,len(T)) for p in B)!=k[2]:continue
   return k,list(T.keys())
 raise AssertionError
def order(core):
 t,n,a,b,c=core
 P=[(a,b),(a,c),(b,c)];nums=[]
 for i,(p,q) in enumerate(P):
  k=key(t,p,q)
  nums.append(sum(math.perm(10-v,d-v) for x,v,d,tt in G[k]))
 # choose a first star with many private positions.  Remaining labels
 # outside the core are interchangeable until assigned.
 return tuple(sorted(range(3),key=lambda i:(len(set(P[i][0]+P[i][1])),nums[i],i)))
@lru_cache(12000)
def frame(i,v,d,TT):
 return tuple(tuple(bits(f))for f in TT if f<1024)
@lru_cache(12000)
def options(t,c,e,npriv):
 k,m=pairmap(t,c,e)
 rem=[x for x in range(10)if x not in m]
 result={}
 for i,v,d,cells in G[k]:
  assert len(m)==v
  ff=frame(i,v,d,cells)
  for z in permutations(rem,d-v):
   if npriv<10:
    w=[x for x in z if x>=npriv]
    if w!=list(range(npriv,npriv+len(w))):continue
   h=m+list(z)
   F=tuple(sorted((1<<h[x])|(1<<h[y])|(1<<h[u]) for x,y,u in ff))
   if F in result:
    assert result[F][0]==i
    continue
   result[F]=(i,d,tuple(h),cells)
 return result
def common(core):
 t,n,a,b,c=core
 result=set()
 for (i,j,k),Y in zip([(10,11,12),(10,12,11),(11,12,10)],[a,b,c]):
  V=(*Y,k) if t else Y
  for x,y in zip(V,(*V[1:],V[0])):
   result.add((1<<i)|(1<<j)|(1<<x)|(1<<y))
 return tuple(sorted(result))
def create(i):
 core=cores[i];t,n,a,b,c=core
 rows=[(a,b),(a,c),(b,c)]
 seq=order(core)
 lists=[]
 for slot in seq:
  x,y=rows[slot]
  pos=(n if slot==seq[0]else 10)
  opt=options(t,x,y,pos)
  Q=[]
  others=[a for a in range(10,13) if a!=slot+10]
  for F,(m,d,h,tt) in opt.items():
   positions=tuple(x+1 for x in h)+(0,)*(10-d)+tuple(x+1 for x in others)
   code=tuple(positions[t] for t in ISO[m,tt])+(0,)*(10-d)
   assert len(code)==12
   Q.append((m,d+2,code,F))
  lists.append(Q)
 return seq,common(core),lists
def write(dest,span):
 with open(dest,'wb') as out:
  for i in span:
   seq,B,lists=create(i)
   out.write(struct.pack('<6I',i,cores[i][0],len(B),*seq))
   out.write(struct.pack('<%dH'%len(B),*B))
   for q in lists:
    out.write(struct.pack('<I',len(q)))
    for a,d,m,F in q:
     out.write(struct.pack('<15B',a,d,*m,len(F)))
     out.write(struct.pack('<%dH'%len(F),*F))
   if i%100==0 or i in (909,910):print(i,list(map(len,lists)),flush=True)
if __name__=='__main__':
 assert __debug__
 if len(sys.argv)>1:write('tmp/checkcores.bin',list(map(int,sys.argv[1:])))
 else:write('tmp/cores.bin',range(len(cores)))
