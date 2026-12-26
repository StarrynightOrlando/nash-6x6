"""Extension for N=56 and a two-edge matching with a projected full link."""
from pathlib import Path
import subprocess as sp
cc='../../tmp/cc/ziglang/zig.exe'
def build():
 p=Path('twostep.c').read_text()
 p=p.replace('==8','==10').replace('t3>14','t3>24').replace('newF[61]','newF[63]').replace('x==45','x==43').replace('x==61','x==63').replace('t3-l>6','t3-l>14')
 p=p[:p.index('  printf("%d",row)')]+'''  id=row;
  for(int j=0;j<63;j++)F[j]=newF[j];
  screen(63,10);
''' +p[p.index('\n }\n}',p.index('  printf("%d",row)')):]
 # use the existing 65-facet screen in a separate translation unit
 p=p.replace('static unsigned cell', 'extern void use_init(void);extern void screen(int,int);extern int id,F[72];\\nstatic unsigned cell'.replace('\\n','\n'))
 p=p.replace('int bucket=','use_init();int bucket=')
 a=Path('../../tmp/s13.c').read_text()
 a=a[:a.index('int main(')]+'void use_init(void){\n src=13;K=28;\n'+a[a.index(' for(int f=0;f<8192'):a.index(' char line[1024]')]+'}\n'
 Path('tmp/s13lib.c').write_text(a)
 Path('tmp/double.c').write_text(p)
 sp.run([cc,'cc','-O3','-UNDEBUG','-o','tmp/double.exe','tmp/double.c','tmp/s13lib.c'],check=True)
 sp.run([cc,'cc','-O3','-UNDEBUG','-o','tmp/stars56.exe','stars56.c'],check=True)
if __name__=='__main__':
 build()
 sp.run(['py','run_split.py','double','8','../../../data/eleven.txt'],check=True)
 with open('tmp/double.pass','rb') as f:
  x=sp.run(['../../tmp/o13.exe','28'],stdin=f,capture_output=True,check=True)
  print(x.stderr,x.stdout[:60],flush=True);assert not x.stdout
 sp.run(['py','run_split.py','stars56','8','bases.txt','2','2','2'],check=True)
 with open('tmp/stars56.pass','rb') as f:
  y=sp.run(['../../tmp/s13.exe','28'],stdin=f,capture_output=True,check=True)
  x=sp.run(['../../tmp/o13.exe','28'],input=y.stdout,capture_output=True,check=True)
  print(x.stderr,x.stdout[:60],flush=True);assert not x.stdout
