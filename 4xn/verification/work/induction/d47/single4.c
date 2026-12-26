/* Produce the 12-point bases with 1 or 2 missing edges by visible
   tree or unicyclic insertions. Feed each record to the pattern test.
   Modes: 0 from 44 facets adding degree 10; 1 from 44 facets adding
   degree 9; 2 from 44 adding degree 10 with one restoration; 3 from 43
   adding degree 10. Mode 4 from 35 generates 43-facet bases. */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>
#ifdef NDEBUG
#error assertions required
#endif
typedef uint64_t U;
#define each(i,x) for(U i=(x);i;i&=i-1)
#define ix(x) __builtin_ctzll(x)
#define pc(x) __builtin_popcountll(x)
#define b(x) ((U)1<<(x))
static unsigned cell[45],op[4096],edges[66],pos[4096];
static U adj[45],ALL;
static int row,ID,MODE,N,D,n,vertex;
static long long cnt[12];
static U st[2048];
static int degrees[8192],pairlist[8192][6];
typedef struct {U E,forbid,req; int e,f,h;} Setting;
static Setting R[300];
static int nsets;
static void prepare(void){
 nsets=0;
 memset(st,0,sizeof st);
 int labels[2048]={0};
 for(int j=0;j<N;j++)for(int k=0;k<6;k++){
  int e=pairlist[cell[j]][k];st[e]|=b(j);labels[e]|=cell[j];
 }
 for(int j=0;j<N;j++)for(int k=0;k<6;k++){
  int e=pairlist[cell[j]][k],f=cell[j]^e,r=pc(st[f]);
  if(r!=5&&r!=7)continue;
  if((labels[e]|labels[f])!=2047)continue;
  int h=pc(st[e])+r-10;
  assert(h>=1);
  int shared=labels[e]&labels[f]&~cell[j];
  assert(pc(shared)==h-1);
  U req=0;
  if(shared){
   each(t,st[e])if(cell[ix(t)]&shared)req|=b(ix(t));
   if(pc(req)!=h)continue;
  }
  U forbid=st[f]|(req?(st[e]^req):0);
  R[nsets++]=(Setting){st[e],forbid,req,e,f,h};
 }
 cnt[6]+=nsets;
}
static inline void inverse(const unsigned *B,int e,int f){
 int F[80],m0=0;
 cnt[3]++;
 int el=0,fl=0,lab=0;
 for(int j=0;j<52;j++){
  int t=B[j];
  if((t&e)!=e&&(t&f)!=f){F[m0++]=t;continue;}
  lab|=t;
  int edge;
  if((t&e)==e){el++;edge=e;}else edge=f;
  if((t&f)==f)fl++;
  if(t==(e|f))continue;
  each(p,edge)F[m0++]=(4096|t)^b(ix(p));
 }
 if(m0!=61||el+fl!=12||lab!=4095)return;
 cnt[4]++;
 int all[78],nedge=0;
 for(int j=0;j<61;j++){
  int*L=pairlist[F[j]];
  for(int z=0;z<6;z++)if(!degrees[L[z]]++)all[nedge++]=L[z];
 }
 int deg3=0,odd=0,v=0,t[13]={0},o[13]={0};
 for(int j=0;j<nedge;j++){
  int a=all[j],h=degrees[a];degrees[a]=0;
  if(h<3)continue;
  v++;
  if(h&1){odd++;each(k,a)o[ix(k)]++;
   if(h==3){deg3++;each(k,a)t[ix(k)]++;}
  }
 }
 if(v!=74||deg3>14||odd>28)return;
 int budget=28;
 for(int i=0;i<13;i++){
  int d=t[i],r=(o[i]+1)/2;
  if(d<r)d=r;
  if(i<12&&d<2)d=2;
  budget-=d+(d&1);
 }
 if(budget<0)return;
 cnt[5]++;
 printf("%d",row);
 for(int j=0;j<61;j++)printf(" %d",F[j]);putchar('\n');
}

static void check(U A){
 cnt[0]++;
 int ok[300],choices=0;
 for(int j=0;j<nsets;j++)if(!(A&R[j].forbid)&&pc(A&R[j].E)==R[j].h)ok[choices++]=j;
 if(!choices&&MODE!=4)return;
 cnt[2]++;
 unsigned B[54];int q=0;
 each(z,ALL^A)B[q++]=cell[ix(z)];
 each(z,A){
  int i=ix(z);
  each(y,adj[i]&~A)B[q++]=vertex|(cell[i]&cell[ix(y)]);
 }
 assert(q==n);
 if(MODE==4){
  printf("%lld",cnt[0]-1);
  for(int j=0;j<q;j++)printf(" %u",B[j]);putchar('\n');return;
 }
 for(int j=0;j<choices;j++){
  Setting *h=&R[ok[j]];inverse(B,h->e,h->f);
 }
}
static void grow(U A,U frontier,U blocked,int used,int depth){
 if(depth==D){check(A);return;}
 while(frontier){
  int j=ix(frontier);frontier^=b(j);blocked|=b(j);
  unsigned w=cell[j]&~used;
  if(!w)continue;
  assert(pc(w)==1);
  grow(A|b(j),frontier|(adj[j]&~blocked),blocked,used|w,depth+1);
 }
}
static void work(void){
 if(MODE!=4){prepare();if(!nsets)return;}
 for(int i=0;i<N;i++){
  unsigned f=cell[i];assert(pc(f)==4&&f<vertex);
  each(j,f)op[f^b(ix(j))]^=i;
 }
 for(int i=0;i<N;i++){
  unsigned f=cell[i];adj[i]=0;
  each(j,f){
   int g=op[f^b(ix(j))]^i;
   assert(g<N&&(cell[g]&f)==(f^b(ix(j))));
   adj[i]|=b(g);
  }
 }
 for(int i=0;i<N;i++)each(j,cell[i])op[cell[i]^b(ix(j))]=0;
 if(MODE==2){
  U h[66]={0};
  for(int j=0;j<N;j++)each(x,cell[j])each(y,x&(x-1))h[pos[b(ix(x))|b(ix(y))]]|=b(j);
  for(int k=0;k<55;k++){
   U A=h[k];int r=pc(A);
   if(r>D)continue;
   U front=0;unsigned labels=0;
   each(v,A){int j=ix(v);front|=adj[j];labels|=cell[j];}
   assert(pc(labels)==r+2);
   grow(A,front&~A,A,labels,r);
  }
 }else{
  for(int i=0;i<N;i++){
   U stop=b(i+1)-1;
   grow(b(i),adj[i]&~stop,stop,cell[i],1);
  }
 }
}
int main(int argc,char**argv){
 assert(argc>=6);
 int bucket=atoi(argv[1]),m=atoi(argv[2]),lim=argc>=7?atoi(argv[6]):1000000000;
 MODE=atoi(argv[3]);N=MODE==4?35:MODE==3?43:44;
 vertex=MODE==4?1024:2048;
 D=(int[]){7,6,8,7,6}[MODE];
 ALL=b(N)-1;n=MODE==4?43:MODE==0?53:52;
 assert(MODE>=1&&MODE<=4);
 for(int f=0;f<8192;f++)if(pc(f)==4){
  int z=0;each(x,f)each(y,x&(x-1))pairlist[f][z++]=b(ix(x))|b(ix(y));
 }
 int k=0;
 for(int e=0;e<4096;e++)if(pc(e)==2){pos[e]=k;edges[k++]=e;}
 char ln[1024];
 while(fgets(ln,sizeof ln,stdin)){
  char *p=ln;row=(int)strtol(p,&p,10);if(row%m!=bucket)continue;
  for(int i=0;i<N;i++)cell[i]=(unsigned)strtol(p,&p,10);
  if(!cell[N-1]){assert(MODE==4);continue;}
  assert(strtol(p,&p,10)==0);
  work();cnt[1]++;
  if(cnt[1]==lim)break;
 }
 for(int j=0;j<7;j++)fprintf(stderr,"%lld ",cnt[j]);fputc('\n',stderr);
}
