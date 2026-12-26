"""Materialize all inclusion-minimal restoration edge sets and rooted sphere frames."""
from canon import bits
from itertools import permutations
from collections import defaultdict
def graphmap(old,new):
 v=[bits(x) for x in old];w=[bits(x)for x in new]
 match=set(new)
 for tri in w:
  for t in permutations(tri):
   d=dict(zip(v[0],t))
   while True:
    for f in v:
     if sum(x in d for x in f)==2:
      x=next(x for x in f if x not in d)
      edge=sum(1<<d[y] for y in f if y!=x)
      options=[a^edge for a in new if (a&edge)==edge]
      z=[q.bit_length()-1 for q in options if q.bit_length()-1 not in d.values()]
      if len(z)!=1:break
      d[x]=z[0]
    else:
     if len(d)==len(set(sum(v,[]))):
      if {sum(1<<d[x]for x in f)for f in v}==match:return d
      break
     continue
    break
 raise ValueError((old,new))
def main():
 h=[None]+[list(map(int,l.split()[1:]))for l in open('tmp/spheres.out')]
 d=defaultdict(set);M=defaultdict(set)
 for l in open('tmp/fills7.out'):
  i,v,a,*r=map(int,l.split()); d[i].add(frozenset(r[:a]))
 for i,A in d.items():
  for f in sorted(A,key=len):
   if not any(z<=f for z in M[i]):M[i].add(f)
 with open('tmp/minimal.txt','w') as f:
  for i in range(1,16):
   A=M[i]
   print(i,len(A),file=f)
   for e in sorted(tuple(sorted(g)) for g in A):print(len(e),*e,file=f)
 with open('tmp/isom.txt','w') as f:
  for row in open('tmp/rooted.txt'):
   i,t,p,q,r,d,*data=map(int,row.split())
   T=data[p+q:]
   m=graphmap(h[i],T)
   print(i,len(T),*T,len(m),*(m[i]for i in range(len(m))),file=f)
if __name__=='__main__':main()
