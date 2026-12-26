import requests,base64,time
from pathlib import Path
out=Path('tmp/unresolved374225.facets.txt')
prefix='https://raw.githubusercontent.com/SoulSniper-V2/nash-equilibria-4x6/d51df8f9bb49bc047a165fe61aa1012b129237cb/four-by-eight/'
for f in ['unresolved374225.facets.txt','SHA256SUMS-4x8.txt']:
 if Path('tmp/'+f).exists():continue
 for a in range(5):
  try:
   u=prefix+f
   r=requests.get(u,timeout=22)
   if r.ok:b=r.content
   else:
    r=requests.get('https://api.github.com/repos/SoulSniper-V2/nash-equilibria-4x6/contents/four-by-eight/'+f,timeout=18)
    b=base64.b64decode(r.json()['content'])
   Path('tmp/'+f).write_bytes(b);print(b[:512]);break
  except Exception:time.sleep(a+1)
