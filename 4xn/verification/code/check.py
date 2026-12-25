"""Exact, self-contained checker of the final rank-five contradictions. No numerical libraries."""
from itertools import combinations,permutations
from collections import Counter
import json
from pathlib import Path
if not __debug__:raise RuntimeError("Do not use -O")
V=range(11)
index={tuple(x):j+1 for j,x in enumerate(combinations(V,5))}
def sign(x):
 z=1
 for j,i in enumerate(x):
  z*=(-1)**sum(k>i for k in x[:j])
 return z*index[tuple(sorted(x))]
def gp():
 for core in combinations(V,3):
  b=sorted(set(V)-set(core))
  for i,j,k,l in combinations(b,4):
   v=lambda a,b:sign((*core,a,b))
   yield (v(i,j),v(k,l),-v(i,k),v(j,l),v(i,l),v(j,k))
GP=set(gp())
assert len(GP)==11550
def sgn(x):return 1 if x>0 else -1
class Impossible(Exception):pass
def saturate(F):
 # Assign facet sides by propagation, then use 3-term identities with one unknown.
 known={}
 def force(ref,v):
  u=abs(ref);v*=sgn(ref)
  if u in known and known[u]!=v:raise Impossible
  known[u]=v
 sides=[]
 for f in F:
  verts=tuple(i for i in V if (f>>i)&1)
  assert len(verts)==4
  sides.append([sign((*verts,x)) for x in V if x not in verts])
 force(sides[0][0],1)
 old=-1
 while len(known)>old:
  old=len(known)
  for row in sides:
   a=next((i for i in row if abs(i) in known),None)
   if a:
    for i in row:force(i,sgn(a)*known[abs(a)])
  for g in GP:
   missing=[i for i in g if abs(i) not in known]
   if len(missing)>1:continue
   p=[sgn(x*y)*known.get(abs(x),0)*known.get(abs(y),0) for x,y in zip(g[::2],g[1::2])]
   if abs(sum(p))==3:raise Impossible
   if missing and abs(sum(p))==2:
    j=g.index(missing[0]);mate=g[j^1]
    force(g[j],-sgn(sum(p))*sgn(mate)*known[abs(mate)])
 return known
def verify(F,cert):
 try:d=saturate(F)
 except Impossible:return 'sign conflict'
 assert isinstance(cert,list) and cert
 balance=Counter()
 for g,a,b,w in cert:
  assert tuple(g) in GP and 0<=a<3 and 0<=b<3 and a!=b and type(w)==int and w>0
  u=[sgn(x)*d[abs(x)] for x in g]
  t=[u[i]*u[i+1] for i in (0,2,4)]
  # Product a has the unique sign, hence strictly larger absolute value than product b.
  assert t.count(t[a])==1
  for j in [0,1]:
   balance[abs(g[2*a+j])]+=w
   balance[abs(g[2*b+j])]-=w
 assert all(v==0 for v in balance.values())
 return 'strict products'
def main():
 D=Path('data/screen17')
 files=sorted(D.glob('*.res'))
 assert len(files)==42
 catalog={}
 rows=0
 for p in files:
  for l in p.open():
   F=tuple(map(int,l.split()[3:-1]))
   catalog.setdefault(F,str(rows))
   rows+=1
 proof=json.loads(Path('data/proof.json').read_text())
 assert set(proof)==set(catalog.values())
 assert rows==461 and len(catalog)==187
 r=Counter(verify(F,proof[i]) for F,i in catalog.items())
 print(rows,'rows,',len(catalog),'ordered lists,',dict(r))
 print('All surviving first sides excluded.')
if __name__=='__main__':main()
