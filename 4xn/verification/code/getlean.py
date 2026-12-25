"""Optional local toolchain bootstrap. No project files sent to GitHub."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import requests,zipfile,time,hashlib
v='4.12.0'
name=f'lean-{v}-windows'
url=f'https://github.com/leanprover/lean4/releases/download/v{v}/{name}.zip'
size=331118356
target=Path('tmp');target.mkdir(exist_ok=True)
out=target/(name+'.zip')
step=4194304
def fetch(i):
 p=target/f'chunk{i}'
 j=min(size,i+step)-1
 if p.exists() and p.stat().st_size==j+1-i:return
 for a in range(6):
  try:
   r=requests.get(url,headers={'Range':f'bytes={i}-{j}'},timeout=55)
   assert r.status_code==206 and r.headers['content-range']==f'bytes {i}-{j}/{size}' and len(r.content)==j-i+1
   p.write_bytes(r.content)
   print(i,flush=True);return
  except Exception:
   if a==5:raise
   time.sleep(a+1)
if not out.is_file():
 with ThreadPoolExecutor(8) as pool:list(pool.map(fetch,range(0,size,step)))
 with out.open('wb') as f:
  for i in range(0,size,step):
   p=target/f'chunk{i}';f.write(p.read_bytes());p.unlink()
assert hashlib.sha256(out.read_bytes()).hexdigest()=='d93cf763252497754e7b9d2170942db24d3873a890b7c2f7898091c59a68aeb0'
with zipfile.ZipFile(out) as z:
 for p in z.namelist():
  assert p.startswith(name+'/') and '..' not in Path(p).parts
  if p.endswith(('.olean','.dll','/lean.exe')):z.extract(p,target)
