"""Unresolved s=2 matching: no restoration by any endpoint of either pair.
At least one pair has both projected losses 2. Suppress one of these two
while the other retains its path link. Rebuild the intermediate base via
one endpoint of the remaining pair. Generate strict necessary constraints."""
from pathlib import Path
import subprocess as sp
p=Path('paths.c').read_text()
p=p.replace('static int id,slot','static int slot').replace('static int dpen[13][13];','static int dpen[13][13];\nstatic unsigned candidates, oldends;')
a=p.index(' return dpen[n3][odd];')
b=p.index('static void emit',a)
p=p[:a]+''' if(n3>4 || odd>8)return 99;
 if(n3>2 || odd>4 || ((oldends&BIT(v))&&n3!=2))return 1;
 return 0;
}
''' +p[b:]
a=p.index('static void emit')
b=p.index('static inline void step',a)
p=p[:a]+r'''static void emit(void){
 int n3=0,od=0;
 for(int k=0;k<13;k++)for(int t=0;t<k;t++){
  n3+=W[k][t]==3;
  od+=W[k][t]%2;
 }
 if(n3>14||od>28)return;
 hit[10]++;
 unsigned f[63];int n=0;
 uint64_t A=0;
 for(int k=0;k<8;k++)A|=UINT64_C(1)<<route[k];
 assert(__builtin_popcountll(A)==8);
 for(int j=0;j<53;j++)if(!(A>>j&1))f[n++]=cell[j];
 for(int k=0;k<8;k++)for(int l=0;l<4;l++){
  int j=route[k],v=old[j][l];
  if(!(A>>v&1))f[n++]=(cell[j]&cell[v])|4096;
 }
 assert(n==63);
 int chk[13][13]={0};
 for(int h=0;h<63;h++)each(a,f[h])each(b,a&(a-1)){
  int x=ix(a),y=ix(b);
  chk[x][y]++;chk[y][x]++;
 }
 assert(memcmp(chk,W,sizeof W)==0);
 for(int j=0;j<63;j++)F[j]=f[j];screen(63,10);
}
''' +p[b:]
p=p.replace('if(k==8)','if(k==7)').replace('route[8]','route[7]')
p=p.replace('if(labels&incoming)continue;', 'if((labels&incoming)||!(candidates&~(labels|incoming)))continue;')
p=p.replace('static void run(void){','static void run(unsigned possible,unsigned missing,unsigned *facets,int mid){\n id=mid;input++; candidates=possible;oldends=missing;memcpy(cell,facets,53*sizeof(unsigned));')
p=p.replace('j<54','j<53').replace('h<54','h<53')
p=p.replace('assert(W[v][y]>=3);','assert(W[v][y]>=3||((BIT(v)|BIT(y))==missing));')
p=p.replace('  for(int a=0;a<4;a++){\n   slot[a]','  if(!(candidates&~cell[j]))continue;\n  for(int a=0;a<4;a++){\n   slot[a]').replace('traverse(0,cell[j],2)','traverse(0,cell[j],1)')
p=p[:p.index('int main(')]
p+='''
void first(unsigned possible,unsigned missing,unsigned *facets,int mid){
 run(possible,missing,facets,mid);
}
void report(void){
 fprintf(stderr," %lld",input);for(int i=0;i<11;i++)fprintf(stderr," %lld",hit[i]);
 fprintf(stderr," %lld\\n",counter[4][10]);
}
void initialize(void){
 src=13;K=28;
 for(int f=0;f<8192;f++)if(pc(f)==4){
  int s=0,q=0;
  EACH(x,f){tri[f][s++]=f^ONE(x);EACH(z,x^ONE(x))eo[f][q++]=ONE(x)|ONE(z);}
 }
 for(int i=0;i<4096;i++)if(weight(i)==4){
  int j=0;each(s,i)nodes[i][j++]=ix(s);
 }
}
'''
base=Path('../../tmp/s13.c').read_text()
Path('tmp/stage2.c').write_text(base[:base.index('int main(')]+p)
q=Path('twostep.c').read_text()
q=q.replace('static void check(U A){','''extern void first(unsigned,unsigned,unsigned *,int);
extern void initialize(void);extern void report(void);
static void check(U A,int used){''').replace('check(A);','check(A,used);')
q=q.replace(' if(t3>14||!(eight[0]|eight[1]))return;',r''' unsigned possible=0;
 for(int v=0;v<11;v++)if((used>>v)&1){
  int t=0,o=0;
  for(int j=0;j<12;j++)if(j!=v){
   int l=length[b(v)|b(j)];t+=l==3;o+=l&1;
  }
  if(t==2 && o<=4)possible|=b(v);
 }
 if(!possible)return;''')
a=q.index(' for(int k=0;k<2;k++)each')
b=q.index('static void update',a)
q=q[:a]+''' first(possible,(4095^used),B,row);
}
''' +q[b:]
q=q.replace('int bucket=','initialize();int bucket=').replace('"%lld %lld %lld %lld\\n"','"%lld %lld %lld %lld"').replace('cnt[2]);\n}', 'cnt[2]);report();\n}')
Path('tmp/stage1.c').write_text(q)
sp.run(['../../tmp/cc/ziglang/zig.exe','cc','-O3','-UNDEBUG','-o','tmp/nocross.exe','tmp/stage1.c','tmp/stage2.c'],check=True)
