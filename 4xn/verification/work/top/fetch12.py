"""Download only public input data. All computations and results stay local."""
import requests,hashlib,time,lzma
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
URL='https://github.com/mo271/polytope-data/releases/download/v1.0/neighborly12_4inscribed.txt.xz'
N=157288676;B=4194304
def part(i):
 end=min(N,i+B)
 dest=Path(f'tmp/m{i}')
 if dest.is_file() and dest.stat().st_size==end-i:return
 for attempt in range(7):
  try:
   r=requests.get(URL,headers={'Range':f'bytes={i}-{end-1}'},timeout=55)
   assert r.status_code==206 and len(r.content)==end-i and r.headers['Content-Range'].startswith(f'bytes {i}-')
   dest.write_bytes(r.content)
   print(i,flush=True)
   return
  except Exception:
   if attempt==6:raise
   time.sleep(attempt+1)
if __name__=='__main__':
 P=Path('tmp/neighborly12.xz');P.parent.mkdir(exist_ok=True)
 if not P.is_file():
  with ThreadPoolExecutor(6) as pool:list(pool.map(part,range(0,N,B)))
  P.write_bytes(b''.join(Path(f'tmp/m{i}').read_bytes() for i in range(0,N,B)))
 assert hashlib.sha256(P.read_bytes()).hexdigest()=='e9e2df2ce2ca38bf848ac67dba6ecd4ff32ee72575f7e243c7948496e6d3864b'
 with lzma.open(P,'rt') as f:print(f.readline()[:820])
