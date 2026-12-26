import subprocess as sp
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sys,time
name=sys.argv[1]
count=int(sys.argv[2]) if len(sys.argv)>2 else 8
base=sys.argv[3] if len(sys.argv)>3 else 'bases.txt'
args=sys.argv[4:]
def run(i):
 with open('tmp/'+base,'rb') as f,open(f'tmp/{name}{i}.pass','wb') as g:
  p=sp.run(['tmp/'+name+'.exe',str(i),str(count),*args],stdin=f,stdout=g,stderr=sp.PIPE)
  print(i,p.returncode,p.stderr.decode().strip(),round(time.time()-t,1),flush=True)
  p.check_returncode()
  return list(map(int,p.stderr.split()))
t=time.time()
with ThreadPoolExecutor(count) as ex:C=list(ex.map(run,range(count)))
print('TOTAL',list(map(sum,zip(*C))))
with open(f'tmp/{name}.pass','wb') as out:
 for i in range(count):
  out.write(Path(f'tmp/{name}{i}.pass').read_bytes())
