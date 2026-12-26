"""Three simultaneous inverse insertions for m=13, N=56, s in {4,5}.

Run py -B work/induction/low_three.py from any directory where this
path resolves. For s=5 choose a triple avoiding some missing edge. The only input is the project catalogue data/ten.txt.
An optional --relabel changes the local labels and facet order in every row.
"""
from pathlib import Path
from collections import Counter
from itertools import combinations as C, permutations, product
from functools import lru_cache
import sys
Z=(1024,2048,4096)
CATALOGUE=Path(__file__).resolve().parents[2]/'data'/'ten.txt'

def bits(x):
 while x:
  yield x & -x
  x &= x-1

def roots(relabel,s):
 with CATALOGUE.open(encoding='ascii') as f:
  for line in f:
   row,*F=map(int,line.split())
   if len(F) not in (38-s,39-s):continue
   if relabel:
    def perm(t):
     return sum(1 << ((3*(v.bit_length()-1)+row) % 10) for v in bits(t))
    F=[perm(t) for t in reversed(F)]
   yield row,F

def search(F,s):
 """Choose R=3 or 4 restored edges. S is the union, W the double coverage."""
 E={}
 for j,t in enumerate(F):
  for a,b in C(bits(t),2):E[a|b]=E.get(a|b,0)|(1<<j)
 k=len(F)-35+s
 T=sorted(E,key=lambda x:-E[x].bit_count())
 def go(A,j,S,W,count):
  if len(A)==k:
   tr=count-(18+2*k)
   if tr in (0,1) and W.bit_count()==k-tr and S.bit_count()==len(F)-17+s+2*tr:
    yield tr,tuple(sorted(A))
   return
  for i in range(j,len(T)):
   e=T[i];B=E[e]
   if count+(k-len(A))*B.bit_count()<18+2*k:break
   if (W&B) or (S|B).bit_count()>len(F)-15+s or any((a&e) and (E[a]&B) for a in A):continue
   yield from go(A+(e,),i+1,S|B,W|(S&B),count+B.bit_count())
 yield from go((),0,0,0,0)

@lru_cache(None)
def models(k,tau,P):
 """Assign single/double restorers, then centers and pair blockers."""
 H=tuple(range(k));pairs=set(P)
 T=[(i,) for i in H]+list(P)
 M=[]
 for S in C(T,3):
  S=tuple(frozenset(r) for r in S)
  R=tuple(tuple(i for i,t in enumerate(S) if h in t) for h in H)
  if min(map(len,R))==0 or sum(len(r)==3 for r in R)!=tau:continue
  already={tuple(sorted(t)):i for i,t in enumerate(S) if len(t)==2}
  free=sorted(pairs-set(already))
  ij=[(i,j) for i,j in C(range(3),2) if S[i].isdisjoint(S[j])]
  if len(free)!=len(ij):continue
  opts=[[(i,j) for i in R[e] for j in R[f] if not S[i]&S[j]] for e,f in free]
  for choice in product(*opts):
   if sorted(tuple(sorted(t)) for t in choice)!=ij:continue
   tag=[{} for _ in H]
   contacts=[]
   add=[[(len(R[e]) if len(R[e])>1 else 0) for i in range(3)] for e in H]
   for (e,f),i in already.items():tag[e][f]=i;tag[f][e]=i
   for (e,f),(i,j) in zip(free,choice):
    tag[e][f]=i;tag[f][e]=j
    contacts.append((e,f,i,j));add[e][i]+=1;add[f][j]+=1
   cons=[]
   for e in H:
    cons.append((R[e],tuple(sorted(tag[e].items())),tuple((add[e][i],len(S[i])) for i in R[e])))
   M.append((tuple(cons),contacts))
 return M
@lru_cache(None)
def words(n,roots,tag,add):
 """Read the three star arcs in cyclic order. 1/2/3 roots give 0/2/3 transitions."""
 out=[]
 q=len(roots)
 for cuts in C(range(n),q if q>=2 else 0):
  for perm in permutations(roots):
   w=tuple(perm[sum(j<=i for j in cuts)%q] for i in range(n))
   if any(w[k]!=x for k,x in tag):continue
   for r,(a,h) in zip(roots,add):
    length=w.count(r)+a
    if (h==1 and length!=10) or (h==2 and length not in (3,5,7,9)):break
   else:out.append(w)
 return out
def star(F,e):
 E=[f^e for f in F if (f&e)==e]
 t=E[0];r=list(bits(t))
 while True:
  w,=[h^r[-1] for h in E if h&r[-1] and h!=(r[-1]|r[-2])]
  if w==r[0]:break
  r.append(w)
 assert len(E)==len(r)
 return r
def restored(F,tau,E):
 """Reconstruct every facet through the deleted labels from the arc words."""
 H=range(len(E))
 ring=[star(F,e) for e in E]
 links=[tuple(x|y for x,y in zip(r,r[1:]+r[:1])) for r in ring]
 P=tuple((a,b) for a,b in C(H,2) if E[b] in links[a])
 fixed=[f for f in F if not any((f&e)==e for e in E)]
 assert len(fixed)==len(F)-18-len(E)-2*tau
 temp={}
 def arcs(h,cons):
  if (h,cons) in temp:return temp[h,cons]
  R,T,add=cons
  e=E[h];L=links[h];x,y=bits(e)
  tags=tuple(sorted((L.index(E[a]),i) for a,i in T))
  opts=[]
  for w in words(len(L),R,tags,add):
   fs=[]
   if len(R)==3:fs.extend([7168|x,7168|y])
   for pos,a in enumerate(L):
    i=Z[w[pos]];j=Z[w[pos-1]]
    if i!=j:
     g=i|j|ring[h][pos]
     fs.extend([g|x,g|y])
    if a not in E:fs.extend([a|i|x,a|i|y])
   opts.append(fs)
  temp[h,cons]=opts
  return opts
 for cons,contacts in models(len(E),tau,P):
  opts=[]
  for h,T in enumerate(cons):
   L=arcs(h,T)
   if not L:break
   opts.append(L)
  else:
   common=fixed+[Z[i]|Z[j]|a|b for e,f,i,j in contacts for a in bits(E[e]) for b in bits(E[f])]
   for candidate in product(*opts):
    yield common+sum(candidate,[])
@lru_cache(None)
def edges(f):return tuple(j|k for j,k in C(bits(f),2))
def screen(F,s):
 if len(F)!=65-s or len(set(F))!=65-s:return 1
 h={}
 for f in F:
  for e in edges(f):h[e]=h.get(e,0)+1
 if len(h)!=78-s or min(h.values())<3:return 2
 odd=0;d3=0
 for e,n in h.items():
  if n&1:
   odd+=1
   if n==3:d3+=1
 if odd>4*(9-s) or d3>2*(9-s):return 3
 return 4

def graph_check(F):
 # Check incidence, then hit every odd edge link with the available omissions.
 # Once all such cycles are hit, a BFS conflict supplies any further odd cycle.
 adj=[set() for f in F]
 triangles={}
 edge_inc={}
 for j,t in enumerate(F):
  for a in bits(t):
   tri=t^a
   if tri in triangles:
    m=triangles.pop(tri)
    adj[j].add(m);adj[m].add(j)
   else:triangles[tri]=j
  for e in edges(t):edge_inc[e]=edge_inc.get(e,0)|(1<<j)
 if triangles or any(len(n)!=4 for n in adj):return False
 todo=[mask for mask in edge_inc.values() if mask.bit_count()%2]
 todo.sort(key=int.bit_count)
 def find(A,k):
  hit=0;packed=0;count=0
  for cycle in todo:
   if cycle&A==cycle and not cycle&packed:
    if not hit:hit=cycle
    count+=1
    if count>k:return False
    packed|=cycle
  if not hit:
   color={};path={}
   for t in bits(A):
    a=t.bit_length()-1
    if a in color:continue
    color[a]=0;path[a]=t;queue=[a]
    for v in queue:
     for u in adj[v]:
      if not (1<<u)&A:continue
      if u not in color:
       color[u]=1-color[v];path[u]=path[v]|(1<<u);queue.append(u)
      elif color[u]==color[v]:
       hit=path[u]|path[v];break
     if hit:break
    if hit:break
   if not hit:return True
  return k>0 and any(find(A^t,k-1) for t in bits(hit))
 return find((1<<len(F))-1,len(F)-56)

def main(s,relabel=False):
 counts=Counter();seen=Counter()
 for rid,base in roots(relabel,s):
  seen[len(base)]+=1
  for tau,E in search(base,s):
   t=len(E),tau
   counts[t,0]+=1
   for F in restored(base,tau,E):
    h=screen(F,s)
    for r in range(1,h+1):counts[t,r]+=1
    if h==4 and graph_check(F):
     raise ValueError(('Not excluded',rid,E,F))
 print('s =',s,'Catalogue rows:',dict(sorted(seen.items())))
 print('R tau | base sets, reconstructed, distinct facets, edge tests, degree caps, bipartite')
 result=[]
 for t in ((3,0),(4,0),(4,1)):
  row=tuple(counts[t,j] for j in range(5))
  print(*t,'|',*row,0)
  result.append(row)
 if (seen[38-s],seen[39-s])!={4:(2766,431),5:(9060,2766)}[s]:
  raise ValueError('Check catalogue and candidate counts')

if __name__=='__main__':
 for s in (4,5):main(s,'--relabel' in sys.argv)

