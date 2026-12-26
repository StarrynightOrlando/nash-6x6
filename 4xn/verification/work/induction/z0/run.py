"""Run one or more missing-graph branches at s=4, Z empty, 54 marks.
The m1,m2,m3 cases have a matching in the base. The a2,a3 cases have
one pair of adjacent missing edges in the base. See proof.md.
"""
from pathlib import Path
import argparse,os,sys,subprocess as sp,time
HERE=Path(__file__).resolve().parent
PROJECT=HERE.parents[2]
def main():
 default=PROJECT/'tmp'/'cc'/'ziglang'/'zig.exe'
 parser=argparse.ArgumentParser(description=__doc__)
 parser.add_argument('--cc',default=str(default if default.exists() else 'cc'))
 parser.add_argument('--out',type=Path,default=HERE.parent/'build')
 parser.add_argument('--tools',type=Path,default=PROJECT/'tmp')
 parser.add_argument('--case',choices=['m1','m2','m3','a2','a3'],nargs='+',default=['a2','a3','m3','m2','m1'])
 parser.add_argument('--base',type=Path,help='Reuse exactly one existing base table')
 args=parser.parse_args()
 out=args.out.resolve();out.mkdir(exist_ok=True,parents=True)
 env=os.environ.copy()
 cc=[args.cc]
 if Path(args.cc).stem.lower()=='zig':
  cc.append('cc')
  for v in ['GLOBAL','LOCAL']:env.setdefault('ZIG_'+v+'_CACHE_DIR',str(out/v))
 suffix='.exe' if os.name=='nt' else ''
 def compile(name,*src):
  target=out/('z0_'+name+suffix)
  sp.run([*cc,'-O3','-UNDEBUG',*map(str,src),'-o',str(target)],check=True,env=env)
  return target
 exe=compile('merge',HERE/'zmerge.c',HERE/'filter.c')
 table=PROJECT/'data'/'ten.txt'
 if args.base and len(args.case)!=1:raise ValueError('Specify one case with --base')
 for tag in args.case:
  started=time.monotonic();k=int(tag[1])
  base=args.base if args.base else out/('z0_'+tag+'.txt')
  if not args.base:
   if tag=='m1':
    seed=compile('seed',HERE.parent/'d47'/'single4.c');cmd=[seed,'0','1','4','0','0']
   elif tag.startswith('m'):
    match=compile('match',HERE.parent/'matching11.c');cmd=[match,str(k)]
   else:
    touch=compile('touch',HERE/'touching.c');cmd=[touch,str(k)]
   with table.open('rb') as f,base.open('wb') as h:
    sp.run(cmd,stdin=f,stdout=h,check=True)
  mode={1:56,2:6,3:1}[k]
  passed=out/('z0_'+tag+'.pass')
  with base.open('rb') as f,passed.open('wb') as h:
   sp.run([exe,str(mode)],stdin=f,stdout=h,check=True)
  with passed.open('rb') as f:
   r=sp.run([args.tools/('o13'+suffix),'27'],stdin=f,capture_output=True,check=True)
   print(tag,r.stderr.decode().strip(),round(time.monotonic()-started,1),flush=True)
   if r.stdout:
    (out/('z0_'+tag+'.res')).write_bytes(r.stdout)
    raise ValueError('Unresolved signs on '+tag)
if __name__=='__main__':main()

