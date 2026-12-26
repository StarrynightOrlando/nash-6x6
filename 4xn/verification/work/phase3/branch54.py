"""Build and run subset of the 54-pair tests. See coverage.md for the branches."""
from pathlib import Path
import subprocess as sp
import sys,time
cc='../../tmp/cc/ziglang/zig.exe'
P=Path('../top')
def generate():
 sp.run(['py','code/extbuild.py'],cwd='../..',check=True)
 a=Path('../../tmp/s13.c').read_text()
 a=a[:a.index('int main(')]+'void use_init(void){\n src=13;K=27;\n'+a[a.index(' for(int f=0;f<8192'):a.index(' char line[1024]')]+'}\n'
 Path('tmp/s13l54.c').write_text(a)
 # Use 11-point catalogue -> 12 points one missing -> subdivide a universal edge
 p=(P/'twostep.c').read_text().replace('==8','==10').replace('t3>14','t3>28').replace('newF[61]','newF[63]').replace('x==45','x==43').replace('x==61','x==63').replace('t3-l>6','t3-l>18')
 p=p[:p.index('  printf("%d",row)')]+'''  id=row;
  for(int j=0;j<63;j++)F[j]=newF[j];
  screen(63,10);
''' +p[p.index('\n }\n}',p.index('  printf("%d",row)')):]
 p=p.replace('static unsigned cell', 'extern void use_init(void);extern void screen(int,int);extern int id,F[72];\nstatic unsigned cell').replace('int bucket=','use_init();int bucket=')
 Path('tmp/Zmatch.c').write_text(p)
 # Any star of missing edges. The center and leaves have a=0, hence
 # each costs >=2. If a non-leaf has d3>0 or odd edges charge at least 2.
 p=(P/'one.c').read_text()
 a=p.index(' if(num3>16');b=p.index(' int m0=0;',a)
 p=p[:a]+''' int s=12-bits(labels);
 if(num3>2*(11-s)||nodd>4*(11-s))return;
 stats[1]++;
 int budget=2*(11-s);
 for(int k=0;k<13;k++){
  int x=(deg3>>(4*k))&15,y=(odddeg>>(4*k))&15;
  int q=(x+1)/2,o=(y+3)/4;if(o>q)q=o;
  if((!(labels&bit(k)))&&q==0)q=1;
  budget-=q;if(budget<0)return;
 }
 stats[3]++;
''' +p[b:]
 p=p.replace('assert(m0==64);','assert(m0==65-s);')
 p=p.replace('if(depth==7)testA(A|bit(i),labels|v);','if(depth>=2)testA(A|bit(i),labels|v);')
 p=p.replace('else step0(A|bit(i)','if(depth<6)step0(A|bit(i)')
 p=p.replace('K=28','K=27').replace('../../tmp/s13.c','../../../tmp/s13.c')
 Path('tmp/T54.c').write_text(p)
 # Recover the unicycle driver from preserved sources. Do not run its compiler.
 gen=(P/'unicycle.py').read_text()
 env={}
 gen=gen[gen.index("p=Path('one.c')"):gen.index("Path('tmp/unicycle.c')")].replace("Path('one.c')","Path('../top/one.c')")
 exec(gen,{'Path':Path},env);p=env['p']
 a=p.index(' if(num3>14');b=p.index(' int m0=0;',a)
 p=p[:a]+''' if(num3>18||nodd>36)return;
 stats[1]++;
 int budget=5;
 for(int k=0;k<13;k++){
  int x=(deg3>>(4*k))&15,y=(odddeg>>(4*k))&15;
  int q=(x+1)/2,o=(y+3)/4;if(o>q)q=o;
  if(q>1)budget-=q-1;
  if(budget<0)return;
 }
 stats[3]++;
''' +p[b:]
 p=p.replace('K=28','K=27').replace('../../tmp/s13.c','../../../tmp/s13.c')
 Path('tmp/UC54.c').write_text(p)
 for name in ['T54','UC54','Zmatch']:
  sp.run([cc,'cc','-O3','-UNDEBUG','-o',f'tmp/{name}.exe',f'tmp/{name}.c']+(['tmp/s13l54.c'] if name=='Zmatch' else []),check=True)
def stage(name,workers):
 base='../../data/eleven.txt' if name=='Zmatch' else '../top/tmp/bases.txt'
 sp.run(['py','-B','run.py',name,str(workers),base,name],check=True)
 orient(name)
def orient(name):
 with open(f'tmp/{name}.pass','rb') as f,open(f'tmp/{name}.res','wb') as out:
  r=sp.run(['../../tmp/o13.exe','27'],stdin=f,stdout=out,stderr=sp.PIPE,check=True)
  print(name,r.stderr.decode(),flush=True)
if __name__=='__main__':
 if 'build' in sys.argv:generate()
 for name in ['Zmatch','T54','UC54']:
  if name in sys.argv:stage(name,int(sys.argv[-1]))
