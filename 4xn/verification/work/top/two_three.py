"""Extra 56-mark reductions with two or three missing edges.
First run replay.py --extended. Compile changes only files in tmp.
All loops are finite. The checkpoint option checks earlier completed searches
on the same locally retained raw inputs. The default regenerates all of them.
"""
from pathlib import Path
from replay import py,run,root,sha,split,sign
import sys
import subprocess as sp
assert __debug__
assert sha(root/'data/ten.txt')=='e8134e887707012d55b99fbc17cc638071c82f112a951bab4c4c0fbf4391ba3c'
assert sha('tmp/bases.txt')=='0f67859f89bbacb8a7017f6432f3174bdaa5486fc72abdc4732e76976ee11d7e'
assert sha(root/'data/eleven.txt')=='aa25ee4dbd075710f1435df4ddca710ae0c3186a8f38b89d10a6eac98c69c768'
def forward(name,k=28):
 with open('tmp/'+name+'.pass','rb') as f:
  r=sp.run([root/'tmp/s13.exe',str(k)],stdin=f,capture_output=True,check=True)
  assert not r.stdout
  print('no 56-mark bipartite selection for',name,flush=True)
def signs(name,n,k):
 r=run([root/'tmp/o13.exe','28'],inp='tmp/'+name+'.pass')
 assert r.split()==['input',str(n),'sets',str(k),'orientations',str(k),'survive','0']
if __name__=='__main__':
 if '--checkpoint' not in sys.argv:
  py('pairs56.py')
  py('unicycle.py')
  a=split('unicycle')
  assert a[1:]==[11069629606,10702589,0,25854,1]
  py('no_cross.py')
  b=py('run_split.py','nocross',8,'../../../data/eleven.txt',short=True)
  assert '114044, 114044, 8]' in b
  py('overlap.py')
  r=py('run_split.py','overlap',6,'../../../data/eleven.txt',short=True)
  assert '47231640, 56487630, 896248]' in r
  c=split('stars56',1,3,3)
  assert c[8::4]==[752949,185583,19808,0]
  py('ha.py')
 signs('double',2,8)
 signs('unicycle',1,4)
 signs('nocross',8,32)
 signs('overlap',0,0)
 assert sum(1 for _ in open('tmp/stars56.pass','rb'))==958340
 forward('stars56')
 for i in [0,1,2]:assert Path(f'tmp/ha{i}.log').read_bytes()==b''
 print('PASS: extra eliminations for two and three missing edges.')
