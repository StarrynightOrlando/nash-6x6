"""Reproducible tests s=3 and Z nonempty at N=54 (or 52).
Assumes branch54.generate(), 'tmp/seed.pass' from base.c mode 4.
Use project/work/phase3 as working directory. Inputs stay read-only."""
from pathlib import Path
import subprocess as sp,sys
def compile(k):
 assert k in (26,27)
 D=2*(62-2*k)
 tail='tmp/s13l54.c'
 z=Path('tmp/Zmatch.c').read_text()
 assert 't3-l>18' in z
 z=z.replace('B[53]','B[52]').replace('q==53','q==52').replace('j<53','j<52').replace('newF[63]','newF[62]').replace('x==43','x==42').replace('x==63','x==62').replace('j<63','j<62').replace('screen(63','screen(62').replace('t3>28',f't3>{D+10}').replace('t3-l>18',f't3-l>{D}')
 z=z.replace('static unsigned cell','static int NN,DEP,MODE;\nstatic unsigned cell')
 z=z.replace('depth==7','depth==DEP').replace('i<44','i<NN').replace('g<44','g<NN').replace('ALL=b(44)-1;', 'MODE=atoi(argv[3]);NN=MODE==1?43:44;DEP=MODE==0?6:MODE==1?7:8;ALL=b(NN)-1;')
 z=z.replace(' for(int i=0;i<NN;i++){\n  update', ''' int universal=0;
 for(int k=0;k<55;k++)if(length[edges[k]]==9)universal=1;
 if(!universal)return;
 if(MODE==2){
  U h[66]={0};
  for(int j=0;j<NN;j++)each(x,cell[j])each(y,x&(x-1))h[pos[b(ix(x))|b(ix(y))]]|=b(j);
  for(int k=0;k<55;k++){
   U A=h[k];int e=edges[k],r=pc(A);
   if(r>8)continue;
   U front=0;unsigned labels=0;
   each(v,A){int j=ix(v);front|=adj[j];labels|=cell[j];}
   assert(pc(labels)==r+2);
   for(int s=1;s>=-1;s-=2){
    each(v,A)add(cell[ix(v)]^e,s);
    add(e,-s*r);
    each(x,e)add(2048|b(ix(x)),s*r);
    each(x,labels^e)add(2048|b(ix(x)),s*4);
    if(s==1)grow(A,front&~A,A,labels,r);
   }
  }
  return;
 }
 for(int i=0;i<NN;i++){
  update''')
 assert 'int universal' in z
 gen=Path('../top/overlap.py').read_text()
 env={}
 gen=gen[gen.index("p=Path('twostep.c')"):gen.index("Path('tmp/overlap.c')")].replace("Path('twostep.c')","Path('../top/twostep.c')")
 exec(gen,{'Path':Path},env);v=env['p'].replace('high>12','high>'+str(D))
 p=Path('../top/stars56.c').read_text().replace('2*(9-s)',f'2*({65-2*k}-s)')
 p=p.replace('if(s<a||s>sourceS)return;','if(s<a||s!=sourceS)return;')
 a=p.index(' printf("%d",id)')
 p=p[:a]+''' int m=0;
 each(w,ALL^A)F[m++]=face[ix(w)];
 for(int j=0;j<n;j++)F[m++]=out[j];
 assert(m==65-s);ident=id;screen(m,10);
''' +p[p.index('\n}',a):]
 p=p.replace('static int id,sourceS','static int id,sourceS').replace(' int bucket=',' use_init(); int bucket=')
 p=p.replace('static int id,sourceS','extern void use_init(void);extern void screen(int,int);extern int F[72],id;\nstatic int sourceS').replace('ident=id;','')
 for name,src in (('ha',z),('ol',v),('h3',p)):
  f=Path(f'tmp/{name}{k}.c')
  f.write_text(src.replace('use_init();',f'use_init();extern int K;K={k};'))
  sp.run(['../../tmp/cc/ziglang/zig.exe','cc','-O3','-UNDEBUG','-o',f'tmp/{name}{k}.exe',f,tail],check=True)
def stage(k,workers,name):
 tag=f'Z3{2*k}_{name}'
 src='../../data/eleven.txt';args=[]
 if name.startswith('ha'):
  args=[name[-1]]
  if name=='ha1':src='tmp/seed.pass'
  name='ha'
 if name=='h3':
  src='../top/tmp/bases.txt'
  args=['1','3','3']
 sp.run([sys.executable,'-B','run.py',name+str(k),str(workers),src,tag,*args],check=True)
 with open('tmp/'+tag+'.pass','rb') as f,open('tmp/'+tag+'.res','wb') as g:
  x=sp.run(['../../tmp/o13.exe',str(k)],stdin=f,stdout=g,stderr=sp.PIPE,check=True)
 print(tag,x.stderr.decode(),flush=True)
if __name__=='__main__':
 k=int(sys.argv[1]);n=int(sys.argv[2])
 if 'build' in sys.argv:compile(k)
 for name in ('ol','h3','ha0','ha2','ha1'):
  if name in sys.argv or 'all' in sys.argv:stage(k,n,name)
