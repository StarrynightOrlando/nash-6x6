"""Specialize the projected-full search for the lower thresholds.
The library is the same odd-cycle test as the unmodified C graph checker."""
from pathlib import Path
import sys,subprocess as sp
def generate(k,backend='pattern',width=5):
 assert k in (26,27)
 name=backend+str(k)+str(width)
 p=Path('pattern.c').read_text()
 # Rename common symbols in the other file, never in the data tables.
 a=Path('tmp/s13l54.c').read_text()
 own=['adj','F','n','id','counter','star','nb','K']
 a=''.join('#define '+x+' shell_'+x+'\n' for x in own)+a
 shell=Path('tmp/shellZ.c')
 if not shell.exists() or shell.read_text()!=a:shell.write_text(a)
 p=p.replace('static long long cnt[6][8]','static long long cnt[11][10]').replace('prefix[6]','prefix[12]').replace('visit[8]','visit[12]')
 p=p.replace('trie[4096]','trie[100000]').replace('nodes<4096','nodes<100000').replace('highS<=5','highS<=9')
 p=p.replace('void init_patterns(void){','''extern void use_init(void);extern void screen(int,int);
extern int shell_F[72],shell_id,shell_K;
void init_patterns(void){
 use_init();shell_K='''+str(k)+''';''')
 p=p.replace('tmp/words.txt','tmp/words'+('' if width==5 else str(width))+'.txt')
 p=p.replace('2*(9-s)',f'2*({65-2*k}-s)')
 i=p.index(' printf("%d",id)')
 j=p.index('\n}',i)
 p=p[:i]+''' int m=0;shell_id=id;
 each(v,all^A)shell_F[m++]=F[index(v)];
 for(int j=0;j<size;j++)shell_F[m++]=added[j];
 assert(m==65-s);screen(m,10);
''' +p[j:]
 f=Path(f'tmp/{name}.c');f.write_text(p)
 if backend=='pattern':
  lib=Path('patternlib.c').read_text().replace('pattern.c',f.name)
  # Symmetry of the endpoints for the single-hole base.
  lib=lib.replace('total++;work();','''total++;
 if(source==1){
  int deg[12][12]={0};
  for(int j=0;j<n;j++)each(x,F[j])each(y,x&(x-1)){
   deg[index(x)][index(y)]++;deg[index(y)][index(x)]++;
  }
  int m=0;while(m<11&&deg[m][11])m++;assert(m<11);
  U g=0,h=0;
  for(int v=0;v<11;v++)if(v!=m){
   g+=b(deg[v][m]*4);h+=b(deg[v][11]*4);
  }
  if(g>h)return;
 }
 work();''')
 elif backend in ('fast','allstars'):
  lib=Path(backend+'.c').read_text().replace('pattern.c',f.name)
  if backend=='fast':
   D=2*(60-2*k)
   lib=lib.replace('n3>=42',f'n3>={34+D}').replace('need=n3-8',f'need=n3-{D}')
  else:
   lib=lib.replace('2*(9-',f'2*({65-2*k}-').replace('calls[7]','calls[12]').replace('n3>=63','n3>=64')
 else:raise ValueError(backend)
 L=Path(f'tmp/{name}lib.c');L.write_text(lib)
 cc=['../../tmp/cc/ziglang/zig.exe','cc','-O3','-UNDEBUG']
 if backend!='fast':
  sp.run([*cc,'-DMAIN','-o',f'tmp/{name}x.exe',f if backend=='pattern' else L,shell],check=True)
 sp.run([*cc,'-o',f'tmp/{name}y.exe','base.c',L,shell],check=True)
if __name__=='__main__':generate(int(sys.argv[1]),sys.argv[2],int(sys.argv[3]))
