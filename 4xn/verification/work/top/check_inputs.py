"""Audit the 12-label base list and encode it for offline replay."""
from pathlib import Path
import hashlib,struct,zlib,sys
def pack():
 known=Path('tmp/unresolved374225.facets.txt')
 assert hashlib.sha256(known.read_bytes()).hexdigest()=='aa90e92ea359061756aab96d8353e2d767b7cb709ec423385adc64a9b52e2ad5'
 ids=set();B=bytearray();struct54=struct.Struct('<I54H')
 D=hashlib.sha256()
 for l in open('tmp/bases.txt'):
  i,*f=map(int,l.split())
  assert len(f)==len(set(f))==54 and i not in ids
  ids.add(i);B.extend(struct54.pack(i,*f))
  D.update((' '.join(map(str,[i,*f]))+'\n').encode())
 assert len(ids)==556062 and 374225 in ids
 print('Raw canonical text',D.hexdigest())
 print('Binary',hashlib.sha256(B).hexdigest())
 Path('catalogue12.bin.z').write_bytes(zlib.compress(B,6))
def unpack():
 B=zlib.decompress(Path('catalogue12.bin.z').read_bytes())
 print('Binary',hashlib.sha256(B).hexdigest())
 assert len(B)==556062*112
 with open('tmp/bases.txt','w') as f:
  for row in struct.iter_unpack('<I54H',B):print(*row,file=f)
if __name__=='__main__':
 if 'pack' in sys.argv:pack()
 else:unpack()
