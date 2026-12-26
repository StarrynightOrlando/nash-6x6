"""Windows. From project root: py -B work/top/replay.py [--extended] [--inputs].
The principal computation is the N=58 test. --extended also verifies conditional
13-label tests for 54,56. --inputs uses the large public source archive.
All checks use assertions. Do not invoke with -O.
"""
import os,subprocess as sp,sys,hashlib,time,ast
from pathlib import Path
assert __debug__
os.chdir(Path(__file__).resolve().parent)
P=Path('tmp');P.mkdir(exist_ok=True)
root=Path('../..')
(root/'tmp').mkdir(exist_ok=True)
cc=root/'tmp/cc/ziglang/zig.exe'
start=time.time()
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def run(cmd,inp=None,cwd=None,short=False):
 print('+',' '.join(map(str,cmd)),flush=True)
 with open(inp if inp else os.devnull,'rb') as f:
  x=sp.run(cmd,stdin=f,stdout=sp.PIPE,stderr=sp.STDOUT,cwd=cwd)
 txt=x.stdout.decode('utf8','replace')
 print(txt.strip().split('\n')[-1] if short and x.returncode==0 else txt.strip(),flush=True)
 x.check_returncode()
 return txt
def py(file,*args,**opt):return run([sys.executable,'-B',file,*map(str,args)],**opt)
def compileC(name,src=None):
 run([cc,'cc','-O3','-UNDEBUG','-std=c2x','-o',P/(name+'.exe'),src or name+'.c'])
def split(name,*args):
 s=py('run_split.py',name,8,'bases.txt',*args,short=True)
 a=ast.literal_eval(s.split('TOTAL ')[-1])
 assert a[0]==556062
 return a
def bip(f,k):
 x=run([root/'tmp/s13.exe',str(k)],inp=P/f)
 assert not x.strip()
def sign(f,k):
 x=run([root/'tmp/o13.exe',str(k)],inp=P/f)
 assert x.count('\n')==1 and x.strip().endswith('survive 0')
def validate():
 py('fetch12.py')
 py('get_extra.py')
 # Decode the raw coordinates again without relying on Qhull or a floating-point hull.
 import lzma
 with lzma.open(P/'neighborly12.xz','rb') as src:
  for i in range(12):
   with open(P/f'points{i}','wb') as out:
    for _ in range(50000):
     line=src.readline()
     if not line:break
     out.write(line)
  assert not src.read(1)
 compileC('integer12','../geometric/integer12.c')
 with (P/'pending').open('wb') as dest:
  sp.run(['tmp/integer12.exe',P/'bases.txt',*(P/f'points{i}' for i in range(12))],stdout=dest,check=True)
 py('../geometric/validate_inputs.py','--root','tmp','--pending','tmp/pending')
if __name__=='__main__':
 assert sha(root/'data/eleven.txt')=='aa25ee4dbd075710f1435df4ddca710ae0c3186a8f38b89d10a6eac98c69c768'
 py('check_inputs.py')
 assert sha('tmp/bases.txt')=='0f67859f89bbacb8a7017f6432f3174bdaa5486fc72abdc4732e76976ee11d7e'
 if '--inputs' in sys.argv:validate()
 py('code/extbuild.py',cwd=root)
 for n in ('s13','o13'):run([cc,'cc','-O3','-UNDEBUG','-o',root/f'tmp/{n}.exe',root/f'tmp/{n}.c'])
 for n in ('paths','stars','twostep'):compileC(n)
 assert split('paths')[-1]==9124
 a=split('stars',1,3,4)
 assert a[8]==391 and a[12]==a[16]==0
 bip('paths.pass',29);bip('stars.pass',29)
 py('check_bip.py','tmp/paths.pass','tmp/stars.pass')
 x=py('run_split.py','twostep',8,'../../../data/eleven.txt',short=True)
 assert ast.literal_eval(x.split('TOTAL ')[-1])==[13935,47231640,3038612,0]
 for file in ('../induction/matching13_relaxed.py','../geometric/matching_audit.py','../geometric/path_audit.py'):
  py(file)
 py('../witness/direct_check.py')
 print('PASS: principal 58-pair screens and the exact double-deletion examples.',round(time.time()-start,1),flush=True)
 if '--extended' in sys.argv:
  compileC('one');compileC('stars56')
  py('tree_centers.py')
  assert split('one')[-1]==33
  sign('one.pass',28)
  assert split('trees')[-1]==8
  sign('trees.pass',28)
  assert split('stars56',1,1,1)[8]==751323
  bip('stars56.pass',28)
  py('compile_walk.py')
  assert split('walk',27)[-1]==82171
  s=py('run_orient.py',27,'tmp/walk.pass',short=True)
  assert ast.literal_eval(s.split('TOTAL ')[-1])==[82171,3332591,3356002,0]
  print('PASS: extended conditional 54- and 56-pair screens.',round(time.time()-start,1),flush=True)
