"""Low-cost independent consistency checks for the three-star files.
No source table is regenerated. No search in the complement is run.
"""
from pathlib import Path
from collections import Counter,defaultdict
from itertools import permutations, product, combinations
from functools import lru_cache
import os,struct,math
P=Path(__file__).resolve().parents[1]/'phase3'
W=P/'tmp'
if not (W/'cores.bin').is_file():
 W=P.parents[1]/'records'/'phase3'/'three'
def rows(f):
 for line in (W/f).read_text().splitlines():
  yield list(map(int,line.split()))
def bits(t):return tuple(j for j in range(13) if t>>j&1)
def transform(F,d):return tuple(sorted(sum(1<<d[v] for v in bits(t)) for t in F))
def aut(F):
 # Propagate the images of one oriented triangle over the connected sphere.
 opposite=defaultdict(set)
 for t in F:
  for v in bits(t):opposite[t^(1<<v)].add(v)
 queue=[F[0]];seen={F[0]};order=[]
 for f in queue:
  for v in bits(f):
   edge=f^(1<<v)
   w,=opposite[edge]-{v};g=edge|(1<<w)
   if g not in seen:
    queue.append(g);seen.add(g)
    order.append((*bits(edge),v,w))
 assert len(queue)==len(F)
 out=[]
 for g in F:
  for perm in permutations(bits(g)):
   d=dict(zip(bits(F[0]),perm))
   for x,y,u,v in order:
    k=opposite.get((1<<d[x])|(1<<d[y]))
    if not k or d[u] not in k:break
    j,=k-{d[u]}
    if d.setdefault(v,j)!=j:break
   else:
    if len(set(d.values()))==len(d) and transform(F,d)==tuple(sorted(F)):out.append(d)
 return out
def tours(t,v):
 if t:return (tuple(v),tuple(reversed(v)))
 return tuple(tuple(r[i:]+r[:i]) for r in (v,v[::-1]) for i in range(len(r)))
def graphkey(t,a,b):
 r=set()
 for x,y in product(tours(t,a),tours(t,b)):
  d=dict(zip(x,range(len(x))))
  r.add(tuple(d.setdefault(k,len(d))for k in y))
 return t,tuple(range(len(a))),min(r)
def run():
 spheres=[None]+[(d,tuple(sorted(F))) for d,*F in rows('spheres.out')]
 assert len(spheres)==16
 maps=[None]+[aut(F) for _,F in spheres[1:]]
 iso={}
 for i,m,*data in rows('isom.txt'):
  F=tuple(data[:m]);d=data[m];p=data[m+1:]
  assert len(p)==d==spheres[i][0] and len(set(p))==d
  assert transform(spheres[i][1],p)==F
  iso[i,F]=p
 seen=set();W0=Counter();keys=set()
 for i,t,r,l,v,d,*data in rows('rooted.txt'):
  F=tuple(data[r+l:]);p=iso[i,F]
  a,b=data[:r],data[r:r+l]
  key=graphkey(t,a,b)
  assert (t,tuple(a),tuple(b))==key
  assert set(a+b)==set(range(v))
  assert len(p)==d+2 and set(p)==set(range(d))|{10,11}
  for x,y,seq in [(10,11,a),(11,10,b)]:
   seq=seq+([y] if t else [])
   assert {f^(1<<x) for f in F if f>>x&1}=={(1<<j)|(1<<k) for j,k in zip(seq,seq[1:]+seq[:1])}
  keys.add(key)
  # Count automorphisms of the pair of prescribed cycles on their used labels.
  stab=0
  for x,y in product(tours(t,a),tours(t,b)):
   m=dict(zip(a,x))
   if all(m.setdefault(u,j)==j for u,j in zip(b,y)) and len(set(m.values()))==v:stab+=1
  fixed={j for j,x in enumerate(p) if x<v or x>=10}
  priv=sum(all(pi[j]==j for j in fixed) for pi in maps[i])
  assert stab and priv
  # The least relabeling of private vertices must be unique.
  code=min(transform(F,[*range(v),*sigma,*range(d,12)]) for sigma in permutations(range(v,d)))
  assert code==F and (i,key,F) not in seen;seen.add((i,key,F))
  # Orbit size in all fully labelled spheres at fixed distinguished labels:
  # domains of fully labelled pair frames partition by the canonical pair.
  W0[i]+=math.factorial(d)//(stab*priv)
 for i,(d,F) in enumerate(spheres[1:],1):
  assert W0[i]*len(maps[i])==math.factorial(d),(i,W0[i],len(maps[i]),d)
 print('Checked rooted orbit sizes:',len(seen),'rows',len(keys),'pair keys',flush=True)
 # Read minimal subsets. Recheck all raw supports for membership and minimality.
 MM=defaultdict(set);g=iter(rows('minimal.txt'))
 for i in range(1,16):
  a,k=next(g);assert a==i
  for _ in range(k):
   n,*E=next(g);assert n==len(E)
   MM[i].add(tuple(sorted(E)))
 def subset(t,G):
  return any(q in G for n in range(1,len(t)+1) for q in combinations(t,n))
 original=defaultdict(set)
 with open(W/'fills7.out') as src:
  for row in src:
   i,d,n,*tail=map(int,row.split())
   assert d==spheres[i][0] and len(tail)==n+d-3+n and n+12-d<=7
   original[i].add(tuple(sorted(tail[:n])))
 for i,M in MM.items():
  assert M<=original[i] and all(subset(e,M) for e in original[i])
  assert all(not subset(e,M-{e}) for e in M)
 print('Checked restoration support reduction:',sum(map(len,original.values())),sum(map(len,MM.values())),flush=True)
 # Each core describes realizable pairs of sphere links on the ten old labels.
 Cores=list(rows('cores.txt'));assert len(Cores)==917
 for t,i,j,k,n,*x in Cores:
  a,b,c=x[:i],x[i:i+j],x[i+j:i+j+k]
  assert i<=j<=k and set(a+b+c)==set(range(n))
  if t:assert {a[0],a[-1]}=={b[0],b[-1]}=={c[0],c[-1]}
  for x,y in ((a,b),(b,c),(a,c)):assert graphkey(t,x,y) in keys
 # Parse binary and cross-check membership/length against the C run headers.
 logs=[]
 for f in ['g0','g1','g90','g91']:
  L=(W/(f+'.err')).read_text().splitlines()
  z=[list(map(int,l.split()[1:])) for l in L if l.startswith('row ')]
  assert sum(a[4] for a in z)==int(L[-4].split()[0])
  assert sum(a[5] for a in z)==int(L[-4].split()[4])
  logs.append(z)
 assert [r[0] for r in logs[0]]==list(range(909))
 assert [r[0]for r in logs[1]]==list(range(910,917))
 assert [r[0]for z in logs[2:] for r in z]==[909,909]
 assert logs[2][0][1:4]==logs[3][0][1:4]
 sizes={r[0]:r[1:4] for z in logs for r in z}
 with open(W/'cores.bin','rb') as f:
  def take(fmt):
   return struct.unpack('<'+fmt,f.read(struct.calcsize('<'+fmt)))
  for num,(t,i,j,k,n,*data) in enumerate(Cores):
   h,t0,count,*order=take('6I')
   assert h==num and t==t0 and sorted(order)==[0,1,2]
   common=take(str(count)+'H')
   a,b,c=data[:i],data[i:i+j],data[i+j:i+j+k]
   wanted=set()
   for seq,x,y,d0 in [(a,10,11,12),(b,10,12,11),(c,11,12,10)]:
    z=seq+([d0] if t else [])
    wanted.update(sum(1<<v for v in [x,y,j0,k0]) for j0,k0 in zip(z,z[1:]+z[:1]))
   assert len(common)==len(wanted) and set(common)==wanted
   for idx,slot in enumerate(order):
    r,=take('I');assert r==sizes[num][idx]
    for _ in range(r):
     frame=take('15B')
     f.seek(2*frame[-1],1)
  assert not f.read(1)
 print('Checked all binary core headers and row counts:',len(Cores),flush=True)
 for fn in ['g0','g1','g90','g91']:
  T=list(rows(fn+'.out'))
  for j,k,*F in T:
   assert j==13 and len(F) in (58,59) and len(set(F))==len(F)
   X=Counter(t for f in F for t in combinations(bits(f),3))
   assert set(X.values())=={2}
 print('Checked all final simplicial incidence tables:',sum(len(list(rows(f+'.out')))for f in ['g0','g1','g90','g91']),flush=True)
if __name__=='__main__':
 assert __debug__
 if os.name=='nt':
  import ctypes
  ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(),0x40)
 run()
