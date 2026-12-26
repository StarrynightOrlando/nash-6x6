"""Index ordered charts over each canonically labelled nine-point base."""
from pathlib import Path
from collections import defaultdict, Counter
from struct import iter_unpack,pack
from itertools import combinations as C
assert __debug__
points=defaultdict(set)
for u,v,va,vb,a,b in iter_unpack('<QQQQII',Path('tmp/charts.bin').read_bytes()):
 # First extension masks a,b on 27 original tetrahedra.
 # va masks the 35 tetrahedra in T+a visible at b, vb the converse.
 points[(v<<64)|u].update([(a,b,va,vb),(b,a,vb,va)])
assert len(points)==23
G=sorted(sum(1<<j for j in c) for c in C(range(9),4))
with open('tmp/tables.in','wb') as out:
 for u,S in sorted(points.items()):
  T=[i for k,i in enumerate(G) if (u>>k)&1];assert len(T)==27
  A=sorted(set(x for x,_,_,_ in S))
  ids={x:i for i,x in enumerate(A)}
  out.write(pack('<II27H',len(A),len(S),*T))
  for x in A:out.write(pack('<I',x))
  for a,b,v,w in sorted(S):
   out.write(pack('<HHQQ',ids[a],ids[b],v,w))
  print(len(A),len(S),max(Counter(x[:2] for x in S).values()),flush=True)
