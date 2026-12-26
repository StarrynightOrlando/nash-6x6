"""s=3 N=56: a universal single restorer subdivides an edge of degree ten.
The 12-point remainder has two missing edges. Cover it using complete
11-point bases and single-missing-edge 11-point bases."""
from pathlib import Path
import subprocess as sp
cc='../../tmp/cc/ziglang/zig.exe'
q=Path('tmp/double.c').read_text()
a=q.index('static void check')
d=q.index('static void update')
g=q[:a]+'''static void check(U A){
 cnt[0]++;
 int q=0,B[43],univ=0;
 for(int k=0;k<55;k++)if(length[edges[k]]==9)univ=1;
 if(!univ)return;
 each(z,ALL^A)B[q++]=cell[ix(z)];
 each(z,A){
  int i=ix(z);
  each(y,adj[i]&~A)B[q++]=1024|(cell[i]&cell[ix(y)]);
 }
 assert(q==43);
 printf("%d",row);
 for(int j=0;j<q;j++)printf(" %d",B[j]);
 puts("");cnt[1]++;
}
'''+q[d:]
g=g.replace('depth==7','depth==6').replace('2048','1024').replace('i<44','i<35').replace('g<44','g<35').replace('b(44)','b(35)')
g=g.replace('cnt[3]++;run();','if(!strtol(p,&p,10)&&cell[34]){cnt[3]++;run();}')
# cap=35. read only bases having 35 facets; never evaluate on short rows
g=g.replace('for(int i=0;i<35;i++)cell[i]=(unsigned)strtol(p,&p,10);','for(int i=0;i<35;i++)cell[i]=(unsigned)strtol(p,&p,10);')
Path('tmp/seed11.c').write_text(g)
q=q.replace('B[53]','B[52]').replace('q==53','q==52').replace('j<53','j<52').replace('newF[63]','newF[62]').replace('x==43','x==42').replace('x==63','x==62').replace('j<63','j<62').replace('screen(63','screen(62').replace('t3>24','t3>22').replace('t3-l>14','t3-l>12')
q=q.replace('static unsigned cell','static int NN,DEP,MODE;\nstatic unsigned cell')
q=q.replace('depth==7','depth==DEP').replace('i<44','i<NN').replace('g<44','g<NN').replace('ALL=b(44)-1;', 'MODE=atoi(argv[3]);NN=MODE==1?43:44;DEP=MODE==0?6:MODE==1?7:8;ALL=b(NN)-1;')
q=q.replace(' for(int i=0;i<NN;i++){\n  update', ''' int universal=0;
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
assert 'int universal' in q
Path('tmp/ha.c').write_text(q)
for name in ['seed11','ha']:
 sp.run([cc,'cc','-O3','-UNDEBUG','-o',f'tmp/{name}.exe',f'tmp/{name}.c','tmp/s13lib.c'],check=True)
if __name__=='__main__':
 sp.run(['py','run_split.py','seed11','6','../../../data/ten.txt'],check=True)
 for i in [0,2,1]:
  sp.run(['py','run_split.py','ha','9','seed11.pass' if i==1 else '../../../data/eleven.txt',str(i)],check=True)
  x=Path('tmp/ha.pass').read_bytes()
  Path(f'tmp/ha{i}.log').write_bytes(x)
  r=sp.run(['../../tmp/o13.exe','28'],input=x,capture_output=True,check=True)
  print('mode',i,r.stderr,r.stdout[:60],flush=True);assert not r.stdout
