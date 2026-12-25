"""Pure Python. Two counts: moment-curve supports and vertices of the actual games."""
from fractions import Fraction as Q
from itertools import combinations
from math import prod
from pathlib import Path
import json
def cyclic(order,d):
 labels=set(order)
 for v in combinations(range(len(order)),d):
  signs=[prod(t-i for i in v) for t in range(len(order)) if t not in v]
  if max(signs)<0 or min(signs)>0:yield frozenset(order[i] for i in v)
def transpose(X):return [list(s) for s in zip(*X)]
def solve(A,y):
 M=[[Q(x) for x in row]+[Q(b)] for row,b in zip(A,y)]
 for j in range(len(M)):
  k=next((k for k in range(j,len(M)) if M[k][j]),None)
  if k is None:return
  M[k],M[j]=M[j],M[k]
  M[j]=[x/M[j][j] for x in M[j]]
  for k,row in enumerate(M):
   if k!=j and row[j]:M[k]=[a-row[j]*b for a,b in zip(row,M[j])]
 return [r[-1] for r in M]
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def pay(order,origin,other):
 d=len(origin);m=len(order)
 # polar defined by moment curve points centered on their centroid
 z=[[Q((order.index(i)+1)**j)-Q(sum(t**j for t in range(1,m+1)),m) for j in range(1,d+1)] for i in range(m)]
 W=transpose([z[i] for i in origin])
 out=[]
 for h in other:
  v=solve(W,z[h])
  den=1-sum(v);assert den>0
  out.append([-x/den for x in v])
 return out
def vertex(M,coords,other):
 # For each support and active payoff basis, solve on that basis.
 # All vertices are covered even before simplicity is established.
 D=len(coords)
 res={frozenset(coords):[Q(0)]*D}
 for k in range(1,min(D,len(M))+1):
  for S in combinations(range(D),k):
   for T in combinations(range(len(M)),k):
    y=solve([[M[i][j] for j in S] for i in T],[1]*k)
    if y is None or min(y)<=0:continue
    v=[Q(0)]*D
    for j,b in zip(S,y):v[j]=b
    t=[dot(row,v) for row in M]
    if max(t)>1:continue
    assert t.count(1)==k
    L=frozenset([x for j,x in enumerate(coords) if j not in S]+[other[i] for i in T])
    assert L not in res
    res[L]=v
 return res
def check(n):
 L=list(range(n+4));W=frozenset(L)
 R=[(i^1) if (i^1)<len(L) else i for i in L]
 P=set(cyclic(L,4));Qf=set(cyclic(R,n))
 hits={f for f in P if W-f in Qf}
 print(n,len(P),len(Qf),len(hits),len(hits)-1,end=' ')
 if n<=9:
  I=sorted(min(hits,key=lambda f:sorted(f)));J=sorted(W-set(I))
  A=pay(R,J,I);BT=pay(L,I,J)
  assert all(max(row)>0 for row in transpose(A)+transpose(BT))
  p=vertex(BT,I,J);q=vertex(A,J,I)
  assert set(p)==P and set(q)==Qf
  games=[]
  for x,v in p.items():
   if W-x not in q or not sum(v):continue
   y=q[W-x];assert sum(y)
   xx=[t/sum(v) for t in v];yy=[t/sum(y) for t in y]
   for vec,M,opp in [(xx,A,yy),(yy,BT,xx)]:
    pays=[dot(r,opp) for r in M]
    assert all((t>0)==(u==max(pays)) for t,u in zip(vec,pays))
   games.append([xx,yy])
  assert len(games)+1==len(hits)
  Path(f'data/game{n}.json').write_text(json.dumps(dict(rows=I,cols=J,A=A,B=transpose(BT),NE=games),default=str,indent=1))
  print(len(p),len(q),len(games))
 else:print('- - -')
if __name__=='__main__':
 print('n facetsK facetsL pairs NE verticesP verticesQ verifiedNE')
 for i in range(2,16):check(i)

