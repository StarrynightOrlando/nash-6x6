"""Independent exact integer checker for a configuration, single and double deletions.
Optional --recover additionally invokes the complete game verifier from the main project.
"""
from pathlib import Path
from itertools import combinations as choose
from collections import Counter
import json,sys
def det(rows):
 if not rows:return 1
 return sum((1-2*(i%2))*x*det([v[:i]+v[i+1:] for v in rows[1:]]) for i,x in enumerate(rows[0]))
def sign(x):
 assert x!=0, 'not in general position'
 return 1 if x>0 else -1
def check(d):
 K,G=d['K'],d['G']
 m=len(G); V=range(m); n=m-4
 assert len(K)==m and m>=9 and m%2
 for points,dim in [(K,4),(G,3)]:
  assert all(len(row)==dim and all(type(x)==int for x in row) for row in points)
 H={t:sign(det([K[i]+[1] for i in t])) for t in choose(V,5)}
 D={t:sign(det([G[i] for i in t])) for t in choose(V,3)}
 plus=set()
 sides={}
 for t in choose(V,4):
  if len({(-1)**i*D[t[:i]+t[i+1:]] for i in range(4)})==1:plus.add(t)
  A,B=set(),set()
  for j in V:
   if j not in t:
    s=(-1)**sum(x>j for x in t)*H[tuple(sorted(t+(j,)))]
    (A if s>0 else B).add(j)
  sides[t]=min([A,B],key=len)
 def facets(removed):
  R=set(removed)
  F={t for t,S in sides.items() if not R.intersection(t) and S<=R}
  assert set().union(*F)==set(V)-R
  S=F&plus
  assert len(S)%2==0
  return F,S
 F,S=facets(())
 E=set(e for f in F for e in choose(f,2))
 missing=sorted(set(choose(V,2))-E)
 N=len(S)
 assert N==d.get('N',N) and len(F)==d.get('facets',len(F))
 singles=[facets([i]) for i in V]
 singlesizes=[len(f) for f,s in singles]
 singlesN=[len(s) for f,s in singles]
 pairs=[]
 for i,j in choose(V,2):
  f,s=facets([i,j])
  pairs.append((N-len(s),i,j,len(s-S),len(f)))
 pairs.sort()
 hist=Counter(p[0] for p in pairs)
 assert d.get('loss',-100) in [-100,min(hist)]
 return dict(m=m,n=n,N=N,NE=N-1,faces=len(F),missing_edges=missing,nu=[sum(i in t for t in S) for i in V],single_facets=singlesizes,single_N=singlesN,all_deletions_missing_edges=max(singlesizes)<(m-1)*(m-4)//2,loss_counts=hist,best_pairs=[p for p in pairs if p[0]==min(hist)],pairs=pairs,marked=sorted(S),unmarked=sorted(F-S))
def main():
 for file in sys.argv[1:]:
  if file=='--recover':continue
  p=Path(file);d=json.loads(p.read_text());out=check(d)
  if '--recover' in sys.argv:
   sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'code'))
   import witness
   game=witness.recover(d)
   assert game['NE_count']==out['NE'] and set(map(tuple,game['marked']))==set(out['marked'])
   p.with_suffix('.game.json').write_text(json.dumps(game,default=str,indent=2))
   out['recovered_game']=True
  p.with_suffix('.check.json').write_text(json.dumps(out,indent=2))
  print(file,{k:v for k,v in out.items() if k not in ('pairs','marked','unmarked')},flush=True)
if __name__=='__main__':main()
