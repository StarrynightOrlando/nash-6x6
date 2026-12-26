"""Single-threaded exact sign checks for four labels, and upper bound certificates.
Run from this directory: py -B exchange.py
"""
from itertools import combinations as choose, permutations
from collections import Counter
from pathlib import Path
import sys,json
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent))
sys.path.insert(0,str(here.parents[2]/'certificates'))
from local4 import arrays,identity,fixed,pairs
import strong

def bitset(v):return sum(1<<i for i in v)
def bits(s):
 while s:
  yield (s&-s).bit_length()-1
  s&=s-1

def side(G,k):
 # For an independent ordered set B, [B,i] at every i outside B.
 out={}
 for q,t in G.items():
  for j,i in enumerate(q):
   a=bitset(q)^(1<<i)
   out.setdefault(a,{})[i]=t*(-1 if (k-j-1)%2 else 1)
 return out


class Check:
 def __init__(self,obj,validate=True):
  V,d,X,Y=arrays(obj)
  self.source=obj
  self.V=V;self.d=d;self.n=len(V)-d;self.m=len(V);self.full=(1<<len(V))-1
  self.X=X;self.Y=Y
  self.K=side(X,d+1)
  self.G=side(Y,d-1)
  self.Kfac={f for f,v in self.K.items() if len(set(v.values()))==1}
  self.Gpos=set()
  self.cord={}
  for f in self.K:

   vals={i:(-1 if k%2 else 1)*Y[tuple(bits(f^(1<<i)))] for k,i in enumerate(bits(f))}
   self.cord[f]=vals
   if len(set(vals.values()))==1:self.Gpos.add(f)
  self.S=self.Kfac & self.Gpos
  self.N=len(self.S)
  if validate:
   assert self.S=={bitset(f) for f in pairs(V,d,X,Y)}
   if 'N' in obj:assert self.N==obj['N']
  self.k=K={};self.g=G={}
  for b in map(bitset,choose(V,2)):
   D={f for f in self.Gpos if not f&b and len({s for i,s in self.K[f].items() if not (b>>i&1)})==1}
   C={f for f in self.Kfac if f&b==b and len({s for i,s in self.cord[f].items() if not (b>>i&1)})==1}
   K[b]=D;G[b]=C
   assert not len(C)%2 and not len(D)%2
   if validate:
    assert self.N==len(C)+len(D)+sum((f&b).bit_count()==1 for f in self.S)-len(C-self.S)-len(D-self.S)
 def CD(self,c,d):
  return {f for f in self.K if f&c==c and not f&d and
          len({s for i,s in self.K[f].items() if not (d>>i&1)})==1 and
          len({s for i,s in self.cord[f].items() if not (c>>i&1)})==1}
 def ratios(self,q):
  a,b,c,d=q
  avoid=(1<<b)|(1<<d)
  ans=[]
  for table,anchor in ((self.K,c),(self.G,a)):
   states=[True]*4
   for f,z in table.items():
    if f&avoid:continue
    index=(f>>a&1)+2*(f>>c&1)
    if z[b]*z[d]!=(-1 if f>>anchor&1 else 1):states[index]=False
   ans.append(tuple(states))
  return ans
 def report(self,q,verbose=False):
  a,b,c,d=tuple(1<<i for i in q);U=a|b|c|d
  z=[set() for _ in range(16)]
  for f in self.S:
   j=sum(1<<k for k,i in enumerate((a,b,c,d)) if f&i)
   z[j].add(f&~U)
  K,G=self.ratios(q)
  A,T=all(K),all(G)
  indicators=[]
  if A and T:
   assert not(z[4] or z[14] or z[5] or z[10])
   assert not(z[2]&z[8] or z[7]&z[13] or z[3]&z[9])
   assert z[6]==z[12]
  for r,s,rbit,sbit in ((b,d,2,8),(d,b,8,2)):
   C=a|r;D=c|s
   oldD={f for f in self.S if not f&D};oldC={f for f in self.S if f&C==C}
   tD={x|r for x in z[sbit] if (x|r) in self.Gpos} if K[0] and K[1] else set()
   tC={x|(U^s) for x in z[15-rbit] if (x|(U^s)) in self.Kfac} if G[1] and G[3] else set()
   assert tD<=self.k[D]-oldD and tC<=self.g[C]-oldC
   p=self.N-len(oldD)-len(oldC)-len(tD)-len(tC)
   below=self.CD(C,D)
   if A and T:
    assert z[3]|z[9]<={x&~U for x in below}
    assert p==2*len(z[6])+len(z[1+sbit])-len(z[1+rbit])
   indicators.append((p,len(self.k[D]),len(self.g[C]),len(below),len(tD),len(tC)))
  if verbose:
   print('order',q,'N',self.N,'S categories',list(map(len,z)))
   print('ratios',K,G,'reduced',indicators,'aligned',fixed(self.V,self.d,self.X,self.Y,q))
  return (K,G),z,indicators

def source(n):
 p,g=strong.rows(n)
 return dict(K=p,G=g,N=n*n+2*n-8)
def cyclic(n,d=6):
 c=n+d
 K=[[i**j for j in range(d+1)] for i in range(c)]
 G=[[(-1)**i*(i^1)**j for j in range(d-1)] for i in range(c)]
 return dict(K=K,G=G,N=c*(n*n+2)//6)

if __name__=='__main__':
 for obj in [source(6),source(8),source(10),cyclic(6),cyclic(8)]:
  ck=Check(obj)
  q=ck.V[-4:]
  ck.report(q,True)
  t=ck.N-max(map(len,ck.k.values()))-max(map(len,ck.g.values()))
  m=ck.N-max(len(ck.k[x])+len(ck.g[x]) for x in ck.k)
  print('best distinct vs same',t,m)

