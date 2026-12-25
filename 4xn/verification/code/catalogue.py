"""Extra catalogue audit. Unequal invariants separate types. Exact matching resolves ties."""
from collections import defaultdict,Counter
from itertools import combinations
from functools import lru_cache
import networkx as nx
from pathlib import Path
@lru_cache(None)
def bits(f):return tuple(i for i in range(11) if f>>i&1)
@lru_cache(None)
def edges(f):return tuple(combinations(bits(f),2))
def invariant(F,n):
 H=Counter(e for f in F for e in edges(f))
 assert len(H)-n==len(F) and min(H.values())>=3
 a=[[] for _ in range(n)]
 for (i,j),v in H.items():a[i].append(v);a[j].append(v)
 c=[hash(tuple(sorted(h))) for h in a]
 return hash(tuple(sorted(tuple(sorted(c[i] for i in bits(f))) for f in F)))
def graph(F):
 g=nx.Graph()
 for i,f in enumerate(F):
  for v in bits(f):g.add_edge(i+11,v)
 return g
def audit(name,n,count):
 a=defaultdict(list);k=0;ties=0
 with open('data/'+name+'.txt') as h:
  for l in h:
   i,*F=map(int,l.split());k+=1
   t=invariant(F,n)
   for j,D in a[t]:
    ties+=1
    assert not nx.is_isomorphic(graph(F),graph(D)),(i,j)
   a[t].append((i,F))
 print(n,k,len(a),ties,flush=True);assert k==count
if __name__=='__main__':
 audit('eleven',11,13935)
 audit('ten',10,162004)
