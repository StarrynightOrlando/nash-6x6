"""Build the wider path screen using the existing 13-label search."""
from pathlib import Path
import subprocess as sp
cc='../../tmp/cc/ziglang/zig.exe'
sp.run(['py','code/extbuild.py'],cwd='../..',check=True)
base=Path('../../tmp/s13.c').read_text()
s=Path('paths.c').read_text()
s=s.replace('static int id,slot','static int slot').replace('static int slot','static int slot')
s=s.replace('static void emit(void){','''static void emit(void){
 int n3=0,od=0;
 for(int k=0;k<13;k++)for(int t=0;t<k;t++){
  n3+=W[k][t]==3;
  od+=W[k][t]%2;
 }
 if(n3>2*(65-2*K)||od>4*(65-2*K))return;
 hit[10]++;
''')
s=s[:s.index(' printf("%d",id)')]+''' for(int i=0;i<65;i++)F[i]=f[i];
 screen(65,10);
''' + s[s.index('}\nstatic inline void step'):]
s=s.replace('traverse(0,cell[j],2)','traverse(0,cell[j],4*(65-2*K)-26)')
s=s.replace('dpen[i][j]=p;', '''if(j!=4&&p<2)p=2;
  dpen[i][j]=p+(p%2);''')
s=s.replace('int main(int argc,char**argv){','int main(int argc,char**argv){\n src=13;K=atoi(argv[3]);\n'+base[base.index(' for(int f=0;f<8192'):base.index(' char line[1024]')])
s=s.replace('i<=9;i++','i<=10;i++').replace("fputc('\\n',stderr);","fprintf(stderr,\" %lld\\n\",counter[4][10]);")
s=base[:base.index('int main(')]+'\n\n'+s
Path('tmp/walk.c').write_text(s)
sp.run([cc,'cc','-O3','-UNDEBUG','-o','tmp/walk.exe','tmp/walk.c'],check=True)

