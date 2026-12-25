"""Exact check and payoff recovery from 4D vertices K and a rank-three Gale list G.
JSON schema: K and G are arrays of m rows of lengths 4 and 3, with integers
or rational strings. Source and result are local. Usage: py code/witness.py file.json
"""
from games import Q,solve,transpose,dot,combinations,vertex
from pathlib import Path
from itertools import permutations
import json,sys
def det(M):
 n=len(M)
 if n==1:return M[0][0]
 return sum((-1)**i*x*det([r[:i]+r[i+1:] for r in M[1:]]) for i,x in enumerate(M[0]) if x)
def fromrows(A):
 assert all(type(t) in (int,str) for v in A for t in v)
 return [list(map(Q,p)) for p in A]
def polar(A,I,J):
 d=len(I); m=len(A)
 center=[sum(v)/m for v in transpose(A)]
 X=[[t-u for t,u in zip(v,center)] for v in A]
 W=transpose([X[i] for i in I])
 out=[]
 for j in J:
  b=solve(W,X[j]);assert b is not None
  den=1-sum(b);assert den>0
  out.append([-x/den for x in b])
 return out
def recover(obj):
 G=fromrows(obj['G']);X=fromrows(obj['K']);m=len(G)
 assert m==len(X) and m>=6 and all(len(v)==4 for v in X) and all(len(v)==3 for v in G)
 V=range(m)
 def minor(M,I):
  return det([M[i] for i in I])
 def sg(z):
  assert z!=0,'general position failed'
  return 1 if z>0 else -1
 D={t:sg(minor(G,t)) for t in combinations(V,3)}
 Y=[x+[Q(1)] for x in X]
 H={t:sg(minor(Y,t)) for t in combinations(V,5)}
 F=[];S=[]
 for t in combinations(V,4):
  if len({(-1)**sum(x>j for x in t)*H[tuple(sorted(t+(j,)))] for j in V if j not in t})!=1:continue
  F.append(t)
  if len({(-1)**i*D[t[:i]+t[i+1:]] for i in range(4)})==1:S.append(t)
 assert set().union(*map(set,F))==set(V) and S
 I=list(S[0]);J=[x for x in V if x not in I]
 # Set total weights to zero using a positive circuit through the chosen four.
 B=transpose([G[i] for i in I[:3]])
 dep=solve(B,[-x for x in G[I[3]]])+[Q(1)]
 v=solve(B,[-sum(G[i][j] for i in J) for j in range(3)])+[Q(0)]
 assert min(dep)>0
 t=1+max([0]+[-a/b for a,b in zip(v,dep)])
 for i,x,y in zip(I,v,dep):G[i]=[h*(x+t*y) for h in G[i]]
 assert all(sum(r)==0 for r in transpose(G))
 # Kernel basis: each free column has its own unit row. Their sum is all-ones.
 raw=[]
 for j in [I[3]]+J:
  u=[Q(0)]*m;u[j]=Q(1)
  for i,a in zip(I[:3],solve(transpose([G[i] for i in I[:3]]),[-x for x in G[j]])):u[i]=a
  raw.append(u)
 assert all(sum(r)==1 for r in transpose(raw))
 A=polar(transpose(raw[1:]),J,I);BT=polar(X,I,J)
 P=vertex(BT,I,J);Qv=vertex(A,J,I)
 assert set(P)==set(map(frozenset,F))
 assert {f for f in P if frozenset(V)-f in Qv}==set(map(frozenset,S))
 return dict(rows=I,cols=J,A=A,B=transpose(BT),marked=S,NE_count=len(S)-1)
def demo(m):
 def row(t,d):return [t**j for j in range(1,d+1)]
 return dict(K=[row(i,4) for i in range(m)],G=[[(-1)**j*x for x in row(j,2)]+[(-1)**j] for j in [i^1 if i^1<m else i for i in range(m)]])
if __name__=='__main__':
 if len(sys.argv)==1:
  for m in [10,11,13]:
   d=demo(m);g=recover(d);print(m-4,g['NE_count'])
   Path(f'data/coordinates{m-4}.json').write_text(json.dumps(d))
 else:
  g=recover(json.loads(Path(sys.argv[1]).read_text(encoding='utf-8-sig')))
  print(json.dumps(g,default=str,indent=2))
