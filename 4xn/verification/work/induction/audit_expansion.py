from audit_core import *
def verify():
 src=[None]+[(d,tuple(sorted(f))) for d,*f in rows('spheres.out')]
 autom=[None]+[aut(f) for d,f in src[1:]]
 inv={}
 for i,k,*q in rows('isom.txt'):
  inv[i,tuple(q[:k])]=q[k+1:]
 table=defaultdict(list)
 for i,t,a,b,v,d,*q in rows('rooted.txt'):
  p=inv[i,tuple(q[a+b:])]
  local={j:u for u,j in enumerate(p)}
  funcs=set()
  for f in autom[i]:
   mapping=[p[f[local[x]]] for x in range(d)]+[p[f[local[x]]] for x in (10,11)]
   if mapping[:v]!=list(range(v)) or mapping[-2:]!=[10,11]:continue
   funcs.add(tuple(y-v for y in mapping[v:-2]))
  assert funcs
  table[t,tuple(q[:a]),tuple(q[a:a+b])].append((v,d,tuple(sorted(funcs))))
 @lru_cache(None)
 def cnt(v,d,grp,n):
  if n==10:return perm(10-v,d-v)//len(grp)
  seen=set()
  for assignment in permutations(range(10-v),d-v):
   extra=tuple(x for x in assignment if x>=n-v)
   if extra!=tuple(range(n-v,n-v+len(extra))):continue
   seen.add(min(tuple(assignment[i] for i in g) for g in grp))
  return len(seen)
 @lru_cache(None)
 def expect(t,y,z,n):
  return sum(cnt(v,d,grp,n) for v,d,grp in table[graphkey(t,y,z)])
 data=(W/'cores.bin').read_bytes();pos=0;total=0
 for h,(t,na,nb,nc,n,*q) in enumerate(rows('cores.txt')):
  a,b,c=tuple(q[:na]),tuple(q[na:na+nb]),tuple(q[na+nb:na+nb+nc])
  row,flag,size,*seq=struct.unpack_from('<6I',data,pos);pos+=24+2*size
  assert row==h and t==flag
  for k,slot in enumerate(seq):
   nitems,=struct.unpack_from('<I',data,pos);pos+=4
   l,r=((a,b),(a,c),(b,c))[slot]
   want=expect(t,l,r,n if k==0 else 10)
   assert nitems==want,(h,k,nitems,want)
   seen=set()
   for _ in range(nitems):
    nt=data[pos+14];pos+=15
    key=data[pos:pos+2*nt];pos+=nt*2
    assert key not in seen;seen.add(key)
   total+=nitems
 assert pos==len(data)
 print('Counted',total,'distinct private-star choices over the 917 cores')
if __name__=='__main__':
 assert __debug__
 if os.name=='nt':
  import ctypes
  ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(),0x40)
 from math import perm
 verify()
