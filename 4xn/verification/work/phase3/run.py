import subprocess as sp
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sys,time
t=time.time()
name=sys.argv[1]
n=int(sys.argv[2])
inp=sys.argv[3]
dest=sys.argv[4]
def work(i):
 with open(inp,'rb') as f,open(f'tmp/{dest}.{i}','wb') as out:
  x=sp.run(['tmp/'+name+'.exe',str(i),str(n),*sys.argv[5:]],stdin=f,stdout=out,stderr=sp.PIPE)
  print(i,x.returncode,x.stderr.decode().strip(),round(time.time()-t,1),flush=True)
 x.check_returncode()
 return list(map(int,x.stderr.split()))
with ThreadPoolExecutor(n) as pool:v=list(pool.map(work,range(n)))
print('TOTAL',list(map(sum,zip(*v))),flush=True)
with open('tmp/'+dest+'.pass','wb') as f:
 for i in range(n):f.write(Path(f'tmp/{dest}.{i}').read_bytes())
