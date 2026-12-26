"""Read the front-end checkpoint independently and validate the cyclic horizon.
The optional --counters flag checks the hand-written prefix counters against
PySAT's output on every row. It does not involve a SAT call.
"""
from pathlib import Path
from itertools import combinations as choose
from collections import Counter
import sys
def verify(lines,q,goal,compare=False):
 if compare:
  from packed_formula import CardEnc
  from counter import counter
 base={sum(1<<p for p in (i,(i+1)%q,j,(j+1)%q)) for i,j in choose(range(q),2) if j-i not in (1,q-1)}
 assert len(base)==q*(q-3)//2
 incident={f:tuple(f^(1<<p) for p in range(q) if f&(1<<p)) for f in base}
 X=1<<q
 ids=set();hist=Counter()
 for l in lines:
  source,i,*L=map(int,l.split())
  assert source==q+1 and i not in ids
  ids.add(i)
  seen=set(L)
  assert len(seen)==len(L)
  A=base-seen;horizon=set();v=0
  for f in A:
   v|=f
   horizon.symmetric_difference_update(incident[f])
  assert 2*v.bit_count()-4==len(horizon)
  assert seen==(base-A)|{X|f for f in horizon}
  assert len(L)>=goal
  hist[len(L)]+=1
  if compare:
   edge=Counter()
   for f in L:
    for a,b in choose([i for i in range(q+1) if f&(1<<i)],2):edge[a,b]+=1
   assert min(edge.values())>=3
 if compare:
  for n in range(goal,(q-2)*(q+1)//2+1):
   H=[1000-i for i in range(n)]
   cn=CardEnc.atmost([-x for x in H],n-goal,top_id=1000)
   assert counter(H,goal,1000)==(cn.clauses,cn.nv)
 print('q',q,'goal',goal,'rows',len(ids),'face-count histogram',sorted(hist.items()),flush=True)
 return ids
if __name__=='__main__':
 for q,k,num in [(12,52,2426),(14,74,15955)]:
  file=Path(__file__).with_name(f'shell{q}.txt')
  if file.exists():assert len(verify(file.read_text().splitlines(),q,k,'--counters' in sys.argv))==num
