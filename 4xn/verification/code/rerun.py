"""Metamorphic check, deterministic permutations of every base and every facet order."""
from pathlib import Path
import subprocess,random,concurrent.futures as cf
from collections import Counter
P=Path('tmp/shuffle');P.mkdir(exist_ok=True)
def perm(n):
 r=random.Random(20261225+n)
 w=list(range(n));r.shuffle(w)
 return [sum(1<<w[i] for i in range(n) if m>>i&1) for m in range(1<<n)]
def shuffle(n):
 p=perm(n)
 name='ten' if n==10 else 'eleven'
 rng=random.Random(n+702)
 with open('data/'+name+'.txt') as f, (P/name).open('w') as g:
  for l in f:
   i,*a=map(int,l.split())
   rng.shuffle(a)
   print(i,*[p[x] for x in a],file=g)
def run(row):
 n,lo,hi=row
 key=f'{n}_{lo:06d}'
 name='ten' if n==10 else 'eleven'
 with (P/name).open('rb') as inp,(P/(key+'.txt')).open('wb') as out,(P/(key+'.log')).open('wb') as lg:
  subprocess.run(['tmp/screen.exe',str(n),'17',str(lo),str(hi)],stdin=inp,stdout=out,stderr=lg,check=True)
 with (P/(key+'.txt')).open('rb') as inp,(P/(key+'.res')).open('wb') as out,(P/(key+'.stat')).open('wb') as lg:
  subprocess.run(['tmp/orient.exe','17'],stdin=inp,stdout=out,stderr=lg,check=True)
 p=perm(n)
 if n==10:p=p+[1024+x for x in p]
 inv={x:i for i,x in enumerate(p)}
 for sfx in ['.txt','.res']:
  def norm(path,relabel):
   R=Counter()
   for l in path.open():
    a,b,*w=l.split(); mask=0
    if sfx=='.res':mask=int(w[0]);w=w[1:-1]
    R[b,tuple(sorted((inv[int(x)] if relabel else int(x),(mask>>i)&1) for i,x in enumerate(w)))]+=1
   return R
  assert norm(P/(key+sfx),True)==norm(Path('data/screen17')/(key+sfx),False),key
 print('verified',key,flush=True)
if __name__=='__main__':
 shuffle(10);shuffle(11)
 with cf.ThreadPoolExecutor(10) as ex:list(ex.map(run,[(11,0,14000)]+[(10,i,i+4000) for i in range(0,162004,4000)]))
