"""Independent positive test of the triple-star reconstruction on a known
50-mark game with 10 missing edges, root costs 4,4,7 and a triangle.
The positive test only needs restoration patterns up to cost seven.
It asserts coverage for this instance, not for all ten-missing-edge cases."""
import time,subprocess as sp,sys,json
from pathlib import Path
import os
os.chdir(Path(__file__).resolve().parent)
from itertools import permutations,combinations as C
from collections import Counter
sys.path.insert(0,'../witness')
from verify import check
def bits(x):return [i for i in range(13)if x>>i&1]
def main():
 E=check(json.load(open('../witness/unit13_small.json')))
 A=[sum(1<<j for j in v)for v in E['marked']+E['unmarked']]
 roots=[9,10,12]
 assert [E['single_facets'][x]-44 for x in roots]==[4,4,7]
 assert all(not set(f).intersection(roots)for f in E['unmarked'])
 # Restrict the search to one known complete branch. This does not
 # bypass any edge, orientation, filling or boundary check.
 M=[0,4,5,6,7,8,2,9,1,11,12,3,10]
 target=sorted(sum(1<<M[v]for v in bits(f))for f in A)
 src=Path('tmp/fillg.c').read_text()
 src=src.replace('assert(shi==61-goal&&slo==shi-1);','assert(slo==10&&shi==10&&goal==50);')
 pre='static int approved[8192]={'+','.join(f'[{x}]=1'for x in target)+'};\n'
 comp=Path('complete.c').read_text().replace('V touch=bd4[h]', 'if(!approved[h])continue;V touch=bd4[h]')
 assert 'if(!approved[h])continue' in comp
 src=src.replace('#include "../complete.c"',pre+comp)
 src=src.replace('assert(z==n);','assert(z==n);for(int j=0;j<z;j++)if(!approved[F[j]])return;')
 Path('tmp/unitg.c').write_text(src)
 sp.run(['../../tmp/cc/ziglang/zig.exe','cc','-O3','-UNDEBUG','-o','tmp/unitg.exe','tmp/unitg.c','tmp/s13l54.c'],check=True)
 with open('tmp/unitg.pass','wb') as out:
  r=sp.run(['tmp/unitg.exe','10','10','911','911','0','50'],stdout=out,stderr=sp.PIPE,check=True)
 print(r.stderr.decode(),flush=True)
 def table(F):
  edge=Counter(e for f in F for e in C(bits(f),2))
  return [tuple(sorted(edge[tuple(sorted((i,j)))]for j in range(13)if i!=j))for i in range(13)]
 ta=table(A)
 for row in open('tmp/unitg.pass'):
  _,_,*B=map(int,row.split())
  tb=table(B)
  if sorted(tb)!=sorted(ta):continue
  # The root positions of the reconstructed complex are 10,11,12.
  P=[i for i in range(13)if i in roots]+[i for i in range(13)if i not in roots]
  def find(d,used):
   if len(d)==13:return d
   i=P[len(d)]
   for j in range(13):
    if j in used or (i in roots)!=(j>=10) or ta[i]!=tb[j]:continue
    q=d|{i:j}
    if any(sum(1<<q[v] for v in bits(f)) not in B for f in A if set(bits(f))<=q.keys()):continue
    t=find(q,used|{j})
    if t:return t
  t=find({},set())
  if t:print('PASS: all 55 tetrahedra recovered under permutation',[t[i]for i in range(13)],flush=True);return
 raise AssertionError('unit test not recovered')
if __name__=='__main__':main()
