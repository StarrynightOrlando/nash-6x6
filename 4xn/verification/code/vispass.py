from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import subprocess
from collections import Counter
import time
t=time.time()
def run(i):
 out=subprocess.run(['tmp/o13.exe','26'],input=b''.join(lines[i::40]),capture_output=True,check=True)
 assert out.stderr.startswith(b'input ')
 print(i,out.stderr.decode().strip(),round(time.time()-t,1),flush=True)
 return out.stdout, list(map(int,out.stderr.split()[1::2]))
with open('tmp/visible.txt','rb') as f:
 result=subprocess.run(['tmp/s13.exe','26'],stdin=f,capture_output=True,check=True)
lines=result.stdout.splitlines(keepends=True)
assert len(lines)==2426
Path('tmp/vis26.txt').write_bytes(result.stdout)
print(Counter(len(l.split())-2 for l in lines),flush=True)
with ThreadPoolExecutor(10) as ex:values=list(ex.map(run,range(40)))
data=b''.join(x for x,_ in values)
Path('data/cyclic_base.res').write_bytes(data)
print('totals',list(map(sum,zip(*(y for _,y in values)))),flush=True)

assert list(map(sum,zip(*(y for _,y in values))))==[2426,28096457,29722407,0] and not data
