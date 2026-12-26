"""Low q extensions for 13 vertices.
Use --s 4 for the 54 target (Z nonempty) or --s 7 for the 52 target.
Run triples.py separately for |Z| at least three. Build project s13 and
o13 first. No additional catalogue beyond data/ten.txt, data/eleven.txt.
"""
from pathlib import Path
import argparse
import os
import subprocess as sp
import sys
import time

HERE=Path(__file__).resolve().parent
PROJECT=HERE.parents[2]
sys.path.insert(0,str(HERE.parent/'d54'))
from decagon import make

def main():
 default=PROJECT/'tmp'/'cc'/'ziglang'/'zig.exe'
 parser=argparse.ArgumentParser(description=__doc__)
 parser.add_argument('--cc',default=str(default if default.exists() else 'cc'))
 parser.add_argument('--out',type=Path,default=HERE.parent/'build')
 parser.add_argument('--tools',type=Path,default=PROJECT/'tmp')
 parser.add_argument('--s',type=int,nargs='+',choices=[4,7],default=[4,7])
 parser.add_argument('--only',choices=['decagon','single','pair'])
 opt=parser.parse_args()
 out=opt.out.resolve()
 out.mkdir(exist_ok=True,parents=True)
 suffix='.exe' if os.name=='nt' else ''
 env=os.environ.copy()
 cc=[opt.cc]
 if Path(opt.cc).stem.lower()=='zig':
  cc.append('cc')
  for v in ['GLOBAL','LOCAL']:
   env.setdefault('ZIG_'+v+'_CACHE_DIR',str(out/v))
 def compile(name):
  target=out/('d47_'+name+suffix)
  sp.run([*cc,'-O3','-UNDEBUG',str(HERE/(name+'.c')),'-o',str(target)],check=True,env=env)
  return target
 def screen(raw,goal,dedup):
  if dedup:
   rows={tuple(sorted(map(int,l.split()[1:]))) for l in raw.read_bytes().splitlines()}
   with raw.open('w') as f:
    for j,row in enumerate(sorted(rows)):print(j,*row,file=f)
  passed=raw.with_suffix('.pass')
  with raw.open('rb') as src,passed.open('wb') as dst:
   sp.run([str((opt.tools/('s13'+suffix)).resolve()),str(goal//2)],stdin=src,stdout=dst,check=True)
  with passed.open('rb') as src:
   r=sp.run([str((opt.tools/('o13'+suffix)).resolve()),str(goal//2)],stdin=src,capture_output=True,check=True)
   print(raw.stem,r.stderr.decode('ascii').strip(),flush=True)
   if r.stdout:raise ValueError(('Rank-three survivor',r.stdout[:500]))
 def run(exe,args,label,inputs,goal=None,dedup=False):
  t=time.monotonic();raw=out/(label+'.txt')
  with raw.open('wb') as dst:
   for item in inputs:
    src=item.open('rb') if item else None
    r=sp.run([str(exe),*map(str,args)],stdin=src,stdout=dst,stderr=sp.PIPE,check=True)
    if src:src.close()
    print(label,r.stderr.decode('ascii').strip(),flush=True)
  if goal:screen(raw,goal,dedup)
  print(label,round(time.monotonic()-t,1),'seconds',flush=True)
  return raw
 if opt.only in (None,'decagon'):
  target=compile('decagon')
  make(out/'d47_disk.in')
  for q in opt.s:
   run(target,[q,7 if q==4 else 6],'d47_h'+str(q),[out/'d47_disk.in'],54 if q==4 else 52,True)
 data=PROJECT/'data'
 if opt.only in (None,'pair'):
  target=compile('pair')
  for q in opt.s:
   tables=[data/'ten.txt']+([data/'eleven.txt'] if q==4 else [])
   run(target,[q],'d47_pair'+str(q),tables,54 if q==4 else 52)
 if opt.only in (None,'single'):
  if 7 in opt.s:
   run(compile('single7'),[],'d47_single7',[None],52,True)
  if 4 in opt.s:
   target=compile('single4')
   seed=run(target,[0,1,4,0,0],'d47_seed',[data/'ten.txt'])
   for mode in [1,2,3]:
    table=data/'eleven.txt' if mode!=3 else seed
    run(target,[0,1,mode,0,0],'d47_single4_'+str(mode),[table],54)
if __name__=='__main__':main()
