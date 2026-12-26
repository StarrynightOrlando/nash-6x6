import argparse
import os
from pathlib import Path
import subprocess as sp
here=Path(__file__).resolve().parent
project=here.parents[1]
def main():
 default=project/'tmp'/'cc'/'ziglang'/'zig.exe'
 p=argparse.ArgumentParser(description='Export eleven-vertex bases missing k disjoint pairs')
 p.add_argument('k',type=int,choices=(1,2,3))
 p.add_argument('file',type=Path)
 p.add_argument('--cc',default=str(default if default.exists() else 'cc'))
 p.add_argument('--build',type=Path,default=here/'build')
 a=p.parse_args()
 out=a.build.resolve();out.mkdir(exist_ok=True,parents=True)
 cc=[a.cc];env=os.environ.copy()
 if Path(a.cc).stem.lower()=='zig':
  cc.append('cc')
  for v in ['GLOBAL','LOCAL']:env.setdefault('ZIG_'+v+'_CACHE_DIR',str(out/v))
 target=out/('matching11.exe' if os.name=='nt' else 'matching11')
 sp.run([*cc,'-O3','-UNDEBUG',str(here/'matching11.c'),'-o',str(target)],env=env,check=True)
 a.file.parent.mkdir(exist_ok=True,parents=True)
 with open(project/'data'/'ten.txt','rb') as src,a.file.open('wb') as dst:
  sp.run([str(target),str(a.k)],stdin=src,stdout=dst,check=True)
if __name__=='__main__':main()
