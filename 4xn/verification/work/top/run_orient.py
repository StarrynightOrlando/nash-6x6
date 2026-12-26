from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import subprocess as sp,time,sys
def one(i):
 r=sp.run(['../../tmp/o13.exe',str(k)],input=b''.join(lines[i::50]),capture_output=True,check=True)
 assert r.stderr.startswith(b'input ')
 print(i,r.stderr.decode().strip(),round(time.time()-t,1),flush=True)
 return r.stdout, list(map(int,r.stderr.split()[1::2]))
if __name__=='__main__':
 t=time.time()
 k=int(sys.argv[1]);lines=Path(sys.argv[2]).read_bytes().splitlines(keepends=True)
 print(k,len(lines),flush=True)
 with ThreadPoolExecutor(9) as ex:res=list(ex.map(one,range(50)))
 Path(f'tmp/ang{k}.res').write_bytes(b''.join(p for p,_ in res))
 print('TOTAL',list(map(sum,zip(*(q for _,q in res)))))
