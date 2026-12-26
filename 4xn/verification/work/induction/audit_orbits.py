"""Independent label-orbit count of the three-center registry.
Counts all labeled realizable triples by extension-set intersection, then by
orbit stabilizers of the supplied 917 rows, separately for every length type.
"""
from audit_core import *
from math import factorial as fac,perm
def main():
 K=set()
 for _,t,p,q,r,d,*data in rows('rooted.txt'):
  K.add((t,tuple(data[:p]),tuple(data[p:p+q])))
 @lru_cache(None)
 def extend(t,x):
  rem=tuple(k for k in range(10) if k not in x);k=len(x)
  out=defaultdict(set)
  for t0,a,b in K:
   if t0!=t or len(a)!=k:continue
   n=len(set(a+b))
   for A in tours(t,x):
    for trailing in permutations(rem,n-k):
     labels=A+trailing
     y=tuple(labels[i] for i in b)
     if t:y=min(y,y[::-1])
     else:
      h=y.index(min(y));y=y[h:]+y[:h]
      if y[1]>y[-1]:y=(y[0],)+y[:0:-1]
     out[len(y)].add(y)
  return out
 def aut(t,seq):
  result=0
  for X in product(*(tours(t,x)for x in seq)):
   d={}
   if all(d.setdefault(u,v)==v for x,y in zip(seq,X) for u,v in zip(x,y)) and len(set(d.values()))==len(d):
    result+=1
  return result
 lhs=Counter()
 for t,a,b in sorted(K):
  if len(a)>len(b):continue
  # The pair conjugates which place the first cycle on a prescribed
  # labeled cycle have already been explicitly generated in extend.
  c1=extend(t,a);c2=extend(t,b)
  for n in c1.keys()&c2.keys():
   if n<len(b):continue
   C0=c1[n]&c2[n]
   if not C0:continue
   mult=perm(10,len(set(a+b)))//aut(t,(a,b))
   lhs[t,len(a),len(b),n]+=mult*len(C0)
 print('independently generated',sum(lhs.values()),'ordered labelled triples',flush=True)
 rhs=Counter();seen=set()
 for t,i,j,k,n,*Y in rows('cores.txt'):
  X=(tuple(Y[:i]),tuple(Y[i:i+j]),tuple(Y[i+j:i+j+k]))
  reps=0;stabilizer=0;canon=None
  for permX in permutations(X):
   if tuple(map(len,permX))!=(i,j,k):continue
   reps+=1
   for a in tours(t,permX[0]):
    for b in tours(t,permX[1]):
     d={z:q for q,z in enumerate(a)}
     y=tuple(d.setdefault(z,len(d))for z in b)
     if canon and y>canon[0]:continue
     for c in tours(t,permX[2]):
      dd=d.copy();z=tuple(dd.setdefault(u,len(dd))for u in c)
      if canon is None or (y,z)<canon:canon=(y,z);stabilizer=0
      if (y,z)==canon:stabilizer+=1
  key=(t,i,canon)
  assert key not in seen;seen.add(key)
  assert perm(10,n)*reps%stabilizer==0
  rhs[t,i,j,k]+=perm(10,n)*reps//stabilizer
 print('retained',len(seen),'orbits accounting for',sum(rhs.values()),'labelled triples')
 print('mismatch',lhs-rhs,rhs-lhs)
 assert lhs==rhs
if __name__=='__main__':
 assert __debug__
 if os.name=='nt':
  import ctypes
  ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(),0x40)
 main()
