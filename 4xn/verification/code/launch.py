from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess,sys,time
k=int(sys.argv[1])
outdir=Path('data')/f'screen{k}'
outdir.mkdir(exist_ok=True)
def run(arg):
 source,start,end=arg
 fn='ten' if source==10 else 'eleven'
 key=f'{source}_{start:06d}'
 with open(f'data/{fn}.txt','rb') as inp,open(outdir/(key+'.txt'),'wb') as out,open(outdir/(key+'.log'),'wb') as log:
  subprocess.run(['tmp/screen.exe',str(source),str(k),str(start),str(end)],stdin=inp,stdout=out,stderr=log,check=True)
 print(key,round(time.time()-t,1),flush=True)
t=time.time()
with ThreadPoolExecutor(10) as ex:
 list(ex.map(run,[(11,0,14000)]+[(10,i,i+4000) for i in range(0,162004,4000)]))
