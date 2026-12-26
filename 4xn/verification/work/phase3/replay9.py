"""Reproduce the 13-label continuation locally.
Usage from project root
  py -B work/phase3/replay9.py --stored
  py -B work/phase3/replay9.py --stage 56 --jobs 6
  py -B work/phase3/replay9.py --stage small --jobs 6
  py -B work/phase3/replay9.py --stage roots --jobs 6
  py -B work/phase3/replay9.py --stage middle --jobs 6
  py -B work/phase3/replay9.py --stage all --jobs 6
The old sections are checked separately by work/top/replay.py --extended
and work/top/two_three.py. Never use Python -O or C -DNDEBUG.
Large reference builds write only disposable data under tmp. Run a second
replay in its own extracted project. --stored does not regenerate the
large first-stage enumerations and says exactly what it did verify.
"""
from pathlib import Path
import subprocess as sp,sys,ast,os,argparse,time,re,hashlib
assert __debug__
P=Path(__file__).resolve().parent
os.chdir(P)
root=P.parents[1]
out=P/'tmp';out.mkdir(exist_ok=True)
catalog=root/'data/eleven.txt';ten=root/'data/ten.txt'
bases=P.parent/'top/tmp/bases.txt'
bin0=root/'tmp';bin0.mkdir(exist_ok=True)
cc=Path(os.environ.get('NASH4_ZIG',bin0/'cc/ziglang/zig.exe')).resolve()
O=bin0/'o13.exe';S=bin0/'s13.exe';L=out/'s13l54.c'
record=root/'records/phase3'
def run(args,cwd=None,inp=None,dest=None,short=False):
 args=list(map(str,args))
 print('+',' '.join(args),flush=True)
 with open(inp or os.devnull,'rb') as f:
  if dest:
   with open(dest,'wb')as g:t=sp.run(args,stdin=f,stdout=g,stderr=sp.PIPE,cwd=cwd,check=True)
  else:t=sp.run(args,stdin=f,stdout=sp.PIPE,stderr=sp.STDOUT,cwd=cwd,check=True)
 txt=(t.stderr if dest else t.stdout).decode('utf8','replace')
 print(txt.strip().split('\n')[-1] if short else txt.strip(),flush=True)
 return txt
def py(n,*args,**kw):return run([sys.executable,'-B',n,*args],**kw)
def cc1(name,*files,flags=()):
 run([cc,'cc','-O3','-UNDEBUG',*flags,'-o',out/(name+'.exe'),*files])
def split(name,inp,tag,*args,jobs=None):
 txt=py('run.py',name,jobs or J,inp,tag,*args,short=True)
 return ast.literal_eval(txt.split('TOTAL ')[-1].strip())
def sign(path,expect=None):
 x=sp.run([O,'27'],stdin=path.open('rb'),capture_output=True,check=True)
 stat=list(map(int,x.stderr.split()[1::2]))
 assert len(stat)==4 and not x.stdout and stat[-1]==0,(path,x.stderr,x.stdout[:500])
 if expect is not None:assert stat[:3]==list(expect),(path,stat,expect)
 print(path.name,stat,flush=True)
 return stat
def bip(src,dest,k):
 run([S,k],inp=src,dest=dest)
def hashFile(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def initialize(large=True):
 assert hashFile(ten)=='e8134e887707012d55b99fbc17cc638071c82f112a951bab4c4c0fbf4391ba3c'
 assert hashFile(catalog)=='aa25ee4dbd075710f1435df4ddca710ae0c3186a8f38b89d10a6eac98c69c768'
 if large:
  if not bases.exists():py('check_inputs.py',cwd=P.parent/'top')
  assert hashFile(bases)=='0f67859f89bbacb8a7017f6432f3174bdaa5486fc72abdc4732e76976ee11d7e'
 py('code/extbuild.py',cwd=root)
 for n in ('s13','o13'):
  run([cc,'cc','-O3','-UNDEBUG','-o',bin0/(n+'.exe'),bin0/(n+'.c')])
 if large:py('branch54.py','build')
def spheres(limit=5):
 cc1('spheres','spheres.c')
 cc1('fills','fills.c')
 run([out/'spheres.exe'],dest=out/'spheres.out',short=True)
 dst=out/f'fills{limit if limit!=5 else ""}.out'
 run([out/'fills.exe',limit],inp=out/'spheres.out',dest=dst,short=True)
def generate56(duplicate=False):
 spheres(5);py('canon.py');py('tkeys.py')
 cc1('base','base.c','patternlib.c')
 cc1('pattern','pattern.c')
 cc1('all0','allstars.c',flags=['-DMAIN'])
 cc1('all1','base.c','allstars.c')
 cc1('fast','base.c','fast.c')
 for rev in ([],['--relabel']):
  text=py('../induction/low_three.py',*rev)
  assert '3 0 | 1104 519852 58608 16560 1455 0' in text and '4 1 | 40419 13624 280 0 0 0' in text
 for name,src,dest,exp in (('all0',bases,'cross0',(3025,157)),('all1',catalog,'cross1all',(232219,23429))):
  v=split(name,src,dest,0,4,5);assert (v[-7],v[-1])==exp
  bip(out/(dest+'.pass'),out/(dest+'.bip'),28);assert not (out/(dest+'.bip')).stat().st_size
 seed=split('base',ten,'seed',4,4,5,jobs=1);assert seed[:2]==[431,604922]
 for k,a,b in [(1,31741375,1138),(2,106475372,19120),(3,2275562532,1155566)]:
  tag='r2_'+str(k);src=out/'seed.pass'if k==3 else catalog
  v=split('fast',src,tag,k,5,5)
  assert v[1]==a and v[-1]==b
  bip(out/(tag+'.pass'),out/(tag+'.bip'),28);assert not (out/(tag+'.bip')).stat().st_size
 if duplicate:
  split('pattern',bases,'root0',0,4,5);split('base',catalog,'root1',0,4,5)
  py('compare_roots.py');py('alternate_graph.py')
 print('PASS 56. Requires the preceding top and two_three reductions.',flush=True)
def seed11():
 cc1('seedgen','base.c','patternlib.c')
 assert split('seedgen',ten,'seed',4,4,5,jobs=1)[:2]==[431,604922]
 m=P.parent/'induction/build/match2.txt'
 py('../induction/matching11.py',2,m)
 assert sum(1 for _ in m.open('rb'))==1677297
 return m
def lowerStages():
 py('test54.py')
 for tag,num in [('s1star54',1),('M2',2)]:
  split('stellar54',bases,tag,num,num,num)
  bip(out/(tag+'.pass'),out/(tag+'.bip'),27)
  sign(out/(tag+'.bip'),known[tag+'.bip'])
 for tag,name,src in (('s154','single54',bases),('T54','T54',bases),('UC54','UC54',bases),('Zmatch','Zmatch',catalog)):
  split(name,src,tag);sign(out/(tag+'.pass'),known[tag+'.pass'])
 cc1('charts','charts.c');cc1('join','join.c',L)
 run([out/'charts.exe',out/'charts.bin'],inp=catalog)
 py('tabulate.py',short=True)
 a=split('join',out/'tables.in','join54',27,500,0)
 assert a[-1]==8093147
 sign(out/'join54.pass',known['join54.pass'])
 m=seed11();py('z3.py',27,J,'build','all')
 cc1('pairtrees','pairtrees.c',L)
 cc1('twin','twin.c',L,flags=['-DDEEP'])
 cc1('rapid','rapid.c',L,flags=['-DMAIN','-DDEEP'])
 cc1('rapidb','rapid.c','base.c',L,flags=['-DDEEP'])
 for tag,name,src,a in [('PT54','pairtrees',catalog,(27,0)),('twin54','twin',m,(27,3,0)),('uni30','rapid',bases,(27,31)),('dcir3','rapid',bases,(27,32)),('tree31','rapidb',catalog,(0,27,2030)),('uni31','rapidb',catalog,(0,27,1031))]:
  split(name,src,tag,*a);sign(out/(tag+'.pass'),known[tag+'.pass'])
 for tag in known:
  if tag.startswith('Z354'):sign(out/tag,known[tag])
 print('PASS 54, one through three missing pairs.',flush=True)
def roots54():
 seed11();spheres(7)
 cc1('zpair','zpair.c',L,flags=['-DDEEP']);py('zp.py',J)
 for tag in ('p0','p1','p2a','p2b'):sign(out/(tag+'.pass'),(0,0,0))
 for n in ('clusters','cycforest','coredom','corelib','buildfill'):py(n+'.py',short=True)
 # The two subjobs for 909 partition the choices of the second sphere.
 for tag,i,j,part in [('g0',0,908,[]),('g1',910,916,[]),('g90',909,909,[0,2]),('g91',909,909,[1,2])]:
  st=run([out/'fillg.exe',6,7,i,j,0,54,*part],dest=out/(tag+'.out'),short=True)
  (out/(tag+'.err')).write_text(st)
 makeEnds()
 for script in ('audit_core','audit_orbits','audit_expansion'):py('../induction/'+script+'.py',short=True)
 for s in (6,7):sign(out/f'cfinal{s}.pass',known[f'cfinal{s}.pass'])
 print('PASS 54, six and seven missing pairs.',flush=True)
def makeEnds():
 from collections import Counter
 C=Counter();lines=[];counts=[]
 for name in ('g0','g1','g90','g91'):
  rows=(out/(name+'.err')).read_text().splitlines()
  assert all(t.startswith('row')for t in rows[:-4])
  C.update(int(t.split()[1])for t in rows[:-4])
  counts.append(list(map(int,rows[-3].split())))
  lines.extend((out/(name+'.out')).read_bytes().splitlines(keepends=True))
 assert C==Counter([*range(917),909])
 assert len(lines)==103 and sum(v[8] for v in counts)==1611261
 for s in (6,7):(out/f'cfinal{s}.pass').write_bytes(b''.join(v for v in lines if len(v.split())==67-s))
def middle54():
 # Only the completed tests are scheduled. The five-missing-edge case remains open.
 py('../induction/triples.py','--s',4,5)
 py('../induction/d47/run.py','--s',4)
 py('../induction/d54/run.py')
 py('../induction/z0/run.py')
 spheres(5);py('canon.py');py('tkeys.py')
 cc1('seedgen','base.c','patternlib.c')
 assert split('seedgen',ten,'seed',4,4,5,jobs=1)==[431,604922]
 py('zscreen.py',27,'pattern',5);py('zscreen.py',27,'fast',5)
 cc1('fsym','base.c','tmp/fast275lib.c','tmp/shellZ.c',flags=['-DSYM'])
 cc1('rapid','rapid.c',L,flags=['-DMAIN','-DDEEP'])
 cc1('rapidb','base.c','rapid.c',L,flags=['-DDEEP'])
 cc1('thr','triple.c',L,flags=['-DDEEP'])
 tests=[('pattern275x',bases,'s450',(0,4,5)),('pattern275y',catalog,'s451',(0,4,5)),('fsym',catalog,'q521',(1,5,5)),('fsym',catalog,'q522',(2,5,5)),('rapid',bases,'uni40',(27,41)),('rapid',bases,'double40',(27,44)),('rapidb',catalog,'tree41',(0,27,1040)),('rapidb',catalog,'uni41',(0,27,1041)),('rapidb',catalog,'double41',(0,27,1044)),('thr',bases,'triple40',(27,))]
 for exe,src,tag,a in tests:
  split(exe,src,tag,*a);sign(out/(tag+'.pass'),known.get(tag+'.pass'))
 print('Completed the published middle-branch tests. N=54 with s=5 remains open.',flush=True)
known={'s1star54.bip':(1078,15955,15987),'s154.pass':(34406,1874027,1882060),'T54.pass':(2348,75328,75416),'Zmatch.pass':(1456,53270,53340),'M2.bip':(89,1057,1057),'UC54.pass':(6142,133365,133531),'join54.pass':(929,4279,4279),'Z354_h3.pass':(12,65,65),'Z354_ol.pass':(81,1034,1034),'Z354_ha0.pass':(77,723,723),'Z354_ha2.pass':(77,654,654),'Z354_ha1.pass':(1090,10257,10257),'PT54.pass':(452,2460,2460),'tree31.pass':(837,4093,4093),'uni30.pass':(349,1928,1928),'uni31.pass':(2491,14109,14110),'dcir3.pass':(273,1297,1297),'twin54.pass':(150,1678,1678),'cfinal6.pass':(45,921,921),'cfinal7.pass':(58,332,332),'s450.pass':(0,0,0),'s451.pass':(1,4,4),'q521.pass':(0,0,0),'q522.pass':(1,1,1),'tree41.pass':(31,46,46),'uni40.pass':(3,12,12),'uni41.pass':(31,89,89),'double40.pass':(14,20,20),'triple40.pass':(4,10,10)}
known['double41.pass']=(43,95,95)
if __name__=='__main__':
 cli=argparse.ArgumentParser(description=__doc__)
 cli.add_argument('--jobs',type=int,default=5)
 cli.add_argument('--stage',choices=('56','small','roots','middle','all'))
 cli.add_argument('--stored',action='store_true')
 cli.add_argument('--both',action='store_true',help='Additional independent enumeration of r=0,1 at 56')
 cli.add_argument('--local-tmp',action='store_true',help='Check the work area instead of the packaged final records')
 opt=cli.parse_args();J=opt.jobs
 if opt.stored:
  if not opt.local_tmp:initialize(False)
  results=[sign((out if opt.local_tmp else record/'graph54')/tag,stat)for tag,stat in known.items()]
  print('PASS stored graph records only; no coverage claim from this run.',[sum(x)for x in zip(*results)])
 if opt.stage:
  initialize()
  if opt.stage in ('56','all'):generate56(opt.both)
  if opt.stage in ('small','all'):lowerStages()
  if opt.stage in ('roots','all'):roots54()
  if opt.stage in ('middle','all'):middle54()
 if not opt.stage and not opt.stored:cli.print_help()
