from pathlib import Path
import sys,subprocess as sp
def run(*a):
 sp.run([sys.executable,'-B','run.py',*map(str,a)],check=True)
if __name__=='__main__':
 n=int(sys.argv[1])
 sp.run(['../../tmp/cc/ziglang/zig.exe','cc','-O3','-UNDEBUG','-o','tmp/seedgen.exe','base.c','patternlib.c'],check=True)
 run('seedgen',1,'../../data/ten.txt','seedx',5,0,0)
 for tag,r,source in (('p0',0,'../../data/eleven.txt'),('p1',1,'tmp/seed.pass'),('p2a',2,'tmp/seedx.pass'),('p2b',2,'../induction/build/match2.txt')):
  run('zpair',n,source,tag,27,r,6,7)
  with open('tmp/'+tag+'.pass','rb') as f,open('tmp/'+tag+'.res','wb') as g:
   x=sp.run(['../../tmp/o13.exe','27'],stdin=f,stdout=g,stderr=sp.PIPE,check=True)
  print(tag,x.stderr.decode(),flush=True)
