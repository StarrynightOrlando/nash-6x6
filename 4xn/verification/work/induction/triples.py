"""Three simultaneous inverse insertions for m=13 and N=52 or 54.

Run py -B work/induction/triples.py. The optional --relabel changes the
local labels and facet order in every catalogue row. No SAT solver.
"""
import argparse
import os
import subprocess as sp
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
def screen(F,s,N):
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
 if odd>4*(65-s-N) or d3>2*(65-s-N):return 3
 return 4

def graph_check(F,N):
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
 return find((1<<len(F))-1,len(F)-N)



def load(relabel):
 rows={}
 with CATALOGUE.open(encoding='ascii') as f:
  for line in f:
   row,*F=map(int,line.split())
   if len(F)<28:continue
   if relabel:
    def perm(t):
     return sum(1 << ((3*(v.bit_length()-1)+row) % 10) for v in bits(t))
    F=[perm(t) for t in reversed(F)]
   rows[row]=F
 return rows

def report(s,exe,table,rows):
 cnt=Counter()
 with table.open('rb') as f:
  p=sp.Popen([str(exe),str(s),'emit'],stdin=f,stdout=sp.PIPE,stderr=sp.PIPE)
  for line in p.stdout:
   rid,tau,*E=map(int,line.split())
   k=len(E);F=rows[rid]
   assert len(F)==35-s+k
   cnt[k,0]+=1
   P=tuple((a,b) for a,b in C(range(k),2) if E[a]|E[b] in F)
   if not models(k,tau,P):continue
   cnt[k,1]+=1
   for x in restored(F,tau,E):
    r=screen(x,s,54 if s==4 else 52)
    for h in range(2,2+r):cnt[k,h]+=1
    if r==4:
     if screen(x,s,54)==4:cnt[k,6]+=1
     if graph_check(x,54 if s==4 else 52):raise ValueError(('Unexpected bipartite selection',rid,E,x))
  raw=p.stderr.read().decode('ascii').splitlines()
  if p.wait():raise ValueError(('Base generation failed',raw))
 for l in raw:
  k,n,_,a,c=map(int,l.split())
  assert cnt[k,0]==a+(c if k<5 else 0)
  assert n==sum(len(v)==35-s+k for v in rows.values())
  if not n:continue
  print(s,k,n,*(cnt[k,h] for h in range(7)),0,flush=True)
 models.cache_clear();words.cache_clear()

def main():
 here=Path(__file__).resolve().parent
 default=here.parents[1]/'tmp'/'cc'/'ziglang'/'zig.exe'
 parser=argparse.ArgumentParser(description=__doc__)
 parser.add_argument('--cc',default=str(default if default.exists() else 'cc'))
 parser.add_argument('--out',type=Path,default=here/'build')
 parser.add_argument('--relabel',action='store_true')
 parser.add_argument('--s',type=int,nargs='+',default=[5,6,7,8],choices=range(4,11))
 opt=parser.parse_args()
 out=opt.out.resolve()
 out.mkdir(exist_ok=True,parents=True)
 env=os.environ.copy()
 cc=[opt.cc]
 if Path(opt.cc).stem.lower()=='zig':
  cc.append('cc')
  for v in ['GLOBAL','LOCAL']:
   env.setdefault('ZIG_'+v+'_CACHE_DIR',str(out/v))
 exe=out/('triples.exe' if os.name=='nt' else 'triples')
 sp.run([*cc,'-O3','-UNDEBUG',str(here/'triples.c'),'-o',str(exe)],check=True,env=env)
 rows=load(opt.relabel)
 table=CATALOGUE
 if opt.relabel:
  table=out/'triples_relabel.txt'
  with table.open('w') as f:
   for row,F in rows.items():print(row,*F,file=f)
 print('s R rows base-sets models reconstructed distinct edges degree-target deg54 bip-target',flush=True)
 print('target=54 for s=4, otherwise 52',flush=True)
 for s in opt.s:report(s,exe,table,rows)

if __name__=='__main__':
 if not __debug__:raise SystemExit('Use Python with assertions enabled')
 main()
