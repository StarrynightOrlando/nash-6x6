"""Cross-check two 4x7 coverage algorithms on the same catalogue data."""
from pathlib import Path
import subprocess as sp
from concurrent.futures import ThreadPoolExecutor
from collections import Counter
import time
D=Path('tmp/alternative')
D.mkdir(parents=True,exist_ok=True)
def generate(args):
 n,lo,hi=args
 key=f'{n}_{lo:06d}'
 with open('data/'+('ten' if n==10 else 'eleven')+'.txt','rb') as inp,open(D/(key+'.txt'),'wb') as o:
  m=sp.run(['tmp/alt_shell.exe',str(n),str(lo),str(hi)],stdin=inp,stdout=o,stderr=sp.PIPE,check=True)
 def canon(fn):
  c=Counter()
  with fn.open() as f:
   for l in f:
    src,idx,*F=map(int,l.split())
    c[src,idx,tuple(sorted(F))]+=1
  return c
 ref=canon(Path('data/screen17')/(key+'.txt')); alt=canon(D/(key+'.txt'))
 assert ref==alt, (key,len(alt-ref),len(ref-alt))
 print(key,*m.stderr.decode().strip().split(),sum(ref.values()),flush=True)
 return [*map(int,m.stderr.split()),sum(ref.values())]
if __name__=='__main__':
 with ThreadPoolExecutor(10) as ex:totals=list(ex.map(generate,[(11,0,14000)]+[(10,i,i+4000) for i in range(0,162004,4000)]))
 summary=list(map(sum,zip(*totals)))
 print('prefixes, graphs, retained, original',summary)
 assert summary==[299869985,191866694,58076,58076]
