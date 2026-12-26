"""Check direct and spherical-template candidate lists, including multiplicity."""
from pathlib import Path
from collections import Counter
import hashlib,sys
def read(n):
 a=Counter()
 with Path('tmp/'+n+'.pass').open('rb') as f:
  for row in f:
   i,*v=map(int,row.split());assert len(v) in (60,61)
   a[(i,bytes().join(x.to_bytes(2,'little')for x in sorted(v)))]+=1
 return a
if __name__=='__main__':
 assert __debug__
 for x,y in [('cross0','root0'),('cross1all','root1')]:
  a=read(x);b=read(y)
  assert a==b
  h=hashlib.sha256()
  for (i,key),freq in sorted(a.items()):
   h.update(i.to_bytes(8,'little')+len(key).to_bytes(4,'little')+key+freq.to_bytes(8,'little'))
  print(x,y,sum(a.values()),len(a),h.hexdigest(),flush=True)
  del a,b
