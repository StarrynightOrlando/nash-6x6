/* Produce the 12-point bases with 1 or 2 missing edges by visible
   tree or unicyclic insertions. Feed each record to the pattern test.
   Modes: 0 from 44 facets adding degree 10; 1 from 44 facets adding
   degree 9; 2 from 44 adding degree 10 with one restoration; 3 from 43
   adding degree 10. Modes 4 and 5 from 35 generate 43- and 42-facet
   bases by inserting a tree (one or two new missing pairs). */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>
#ifdef NDEBUG
#error assertions required
#endif
extern void start(int source,int l,int h);
extern void collect(int id,const unsigned *facets);
extern void summary(void);
typedef uint64_t U;
#define each(i,x) for(U i=(x);i;i&=i-1)
#define ix(x) __builtin_ctzll(x)
#define pc(x) __builtin_popcountll(x)
#define b(x) ((U)1<<(x))
static unsigned cell[45],op[4096],edges[66],pos[4096];
static U adj[45],ALL;
static int row,ID,MODE,N,D,n,vertex;
static long long cnt[6];
#ifdef SYM
/* Only used in verification modes on the stated input convention. For
   a single missing edge both endpoints are available for the last
   insertion. For two disjoint pairs, either the minimum endpoint
   restores the opposite pair (covered by mode 2) or it is in mode 3. */
static long long kept;
static int canonical_last(const unsigned *table,int nf,int v){
 unsigned char deg[4096]={0};
 for(int i=0;i<nf;i++)each(a,table[i])each(c,a&(a-1))deg[b(ix(a))|b(ix(c))]++;
 unsigned mask=0;int t=0;
 for(int i=0;i<v;i++)for(int j=0;j<i;j++)if(!deg[b(i)|b(j)]){
  if(mask&(b(i)|b(j)))return 0; /* two incident misses belong to mode 1 */
  mask|=b(i)|b(j);t++;
 }
 assert(t==v-10&&(mask&b(v-1)));
 U best=0;
 for(int i=v-1;i>=0;i--)if(mask&b(i)){
  U signature=0;
  for(int j=0;j<v;j++)if(i!=j)signature+=b(4*deg[b(i)|b(j)]);
  if(i==v-1)best=signature;
  if(signature<best)return 0;
 }
 return 1;
}
#endif
static void check(U A){
 cnt[0]++;
 unsigned B[54];int q=0;
 each(z,ALL^A)B[q++]=cell[ix(z)];
 each(z,A){
  int i=ix(z);
  each(y,adj[i]&~A)B[q++]=vertex|(cell[i]&cell[ix(y)]);
 }
 assert(q==n);
#ifdef SYM
 if(MODE==3&&!canonical_last(B,q,12))return;
 kept++;
#endif
 if(MODE>=4){printf("%lld",cnt[0]-1);for(int k=0;k<q;k++)printf(" %u",B[k]);puts("");}
 else collect(row,B);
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
 MODE=atoi(argv[3]);assert(MODE>=0&&MODE<=5);N=MODE>=4?35:MODE==3?43:44;
 vertex=MODE>=4?1024:2048;
 D=(int[]){7,6,8,7,6,5}[MODE];
 ALL=b(N)-1;n=MODE==5?42:MODE==4?43:MODE==0?53:52;
 if(MODE<4)start(54-n,atoi(argv[4]),atoi(argv[5]));
 int k=0;
 for(int e=0;e<4096;e++)if(pc(e)==2){pos[e]=k;edges[k++]=e;}
 char ln[1024];
 while(fgets(ln,sizeof ln,stdin)){
  char *p=ln;row=(int)strtol(p,&p,10);if(row%m!=bucket)continue;
  for(int i=0;i<N;i++)cell[i]=(unsigned)strtol(p,&p,10);
  if(!cell[N-1]){assert(MODE>=4);continue;}
  assert(strtol(p,&p,10)==0);
#ifdef SYM
  if(MODE==3&&!canonical_last(cell,N,11))continue;
#endif
  work();cnt[1]++;
  if(cnt[1]==lim)break;
 }
 fprintf(stderr,"%lld %lld ",cnt[1],cnt[0]);
#ifdef SYM
 fprintf(stderr,"%lld ",kept);
#endif
 if(MODE<4)summary();
 fputc('\n',stderr);
}
