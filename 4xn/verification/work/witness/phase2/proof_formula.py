from itertools import combinations as choose
from pathlib import Path
import sys,time,json
sys.path[:0]=['../../../code','../../../tmp/lib']
from counter import counter
from pysat.solvers import Solver

from collections import defaultdict, Counter
from functools import lru_cache

@lru_cache(None)
def prep(q):
 I={t:i+1 for i,t in enumerate(choose(range(q),3))}
 def ch(v):return (-1)**sum(a>b for a,b in choose(v,2))*I[tuple(sorted(v))]
 G=None
 return I,ch,G
@lru_cache(None)
def bits(f):return tuple(j for j in range(15) if f>>j&1)
@lru_cache(None)
def enc(q,f,planes):
 I,ch,G=prep(q);t=bits(f)
 r=[(-1)**j*ch(t[:j]+t[j+1:]) for j in range(4)]
 if not planes:return [[-a,b] for a,b in zip(r,r[1:]+r[:1])]
 out=[[-a,b] for a,b in zip(r,r[1:]+r[:1])]
 for a,b in choose(range(q),2):
  if (f>>a)&(f>>b)&1:continue
  if planes==1 and not (f&(1<<a|1<<b)):continue
  s=[ch((a,b,c)) for c in t if c not in (a,b)]
  out.extend([s,[-j for j in s]])
 return out
def formula(F,planes=1,pack=1,q=15,goal=74):
 I,ch,G=prep(q);idx=max(I.values())
 h={f:i+idx+1 for i,f in enumerate(F)}
 clauses=[[1]]
 edges=defaultdict(list)
 for f,v in h.items():
  clauses.extend([[-v]+c for c in enc(q,f,planes)])
  for a,b in choose(bits(f),2):edges[(a,b)].append(v)
 idx+=len(F)
 H=[];grouped=set()
 groups=sorted((sorted(E) for E in edges.values() if len(E)%2),key=lambda E:(len(E),E))
 for E in groups:
  clauses.append([-x for x in E])
  if len(E)!=3 or not pack or grouped.intersection(E):continue
  grouped.update(E)
  a,b,c=E;i,j=idx+1,idx+2;idx+=2
  clauses.extend([[-i,a,b,c],[-j,a,b],[-j,b,c],[-j,a,c],[-j,i]])
  H.extend([i,j])
 H.extend(x for x in h.values() if x not in grouped)
 assert len(H)>=goal
 cn,nv=counter(H,goal,idx)
 clauses.extend(cn)
 return clauses,h,nv
