/* Signed flip paths on ten vertices. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <assert.h>
#include <string.h>
#ifdef NDEBUG
#error Assertions must remain enabled
#endif
#define pc(x) __builtin_popcountll(x)
#define bt(i) (1ULL<<(i))
#define lo(x) __builtin_ctzll(x)
typedef uint64_t U;
typedef struct {int src,dst,t,quad,in,out,touch;unsigned char rise[256];} Step;
typedef struct {int rep,F[8];U initial;Step move[7];unsigned char cost[256];} Poly;
static Poly T[1430];
static int diag[35],missing,limit,depth,start,path[48];
static long long counts[30][8],hits;
static int table(int p,int sign){
 
 int cost[8]={0};
 for(int i=0;i<8;i++){
  int x=T[p].F[i];
  for(int j=0;j<10;j++){
   int m=(1<<j)|(1<<((j+1)%10));
   if((x&m)==m)cost[i]+=(((sign>>i)^j)&1)==0;
  }
 }
 int best=8;
 for(int omit=0;omit<256;omit++){
  int n=pc(omit);if(n>=best)continue;
  for(int j=0;j<7;j++){
   int h=T[p].move[j].in;
   if(!(h&omit)&&((h&sign)==h||!(h&sign))){n=20;break;}
  }
  if(n>=best)continue;
  for(int i=0;i<8;i++)if(!(omit&(1<<i)))n+=cost[i];
  if(n<best)best=n;
 }
 return best;
}
static void init(void){
 int n=0;
 for(int a=0;a<10;a++)for(int b=a+2;b<10;b++)if(a||b<9)diag[n++]=(1<<a)|(1<<b);
 assert(n==35);
 for(int p=0;p<1430;p++){
  assert(scanf("%d",&T[p].rep)==1);
  for(int j=0;j<8;j++)assert(scanf("%d",&T[p].F[j])==1);
  for(int j=0;j<7;j++){
   Step *x=&T[p].move[j];
   assert(scanf("%d%d%d%d",&x->src,&x->dst,&x->t,&x->quad)==4);
   T[p].initial|=bt(x->src);
   for(int k=0;k<8;k++)if((T[p].F[k]&x->quad)==T[p].F[k])x->in|=1<<k;
   assert(pc(x->in)==2);
  }
  for(int s=0;s<256;s++){
   T[p].cost[s]=table(p,s);
   assert(T[p].cost[s]>=2);
  }
 }
 for(int p=0;p<1430;p++)for(int j=0;j<7;j++){
  Step *x=&T[p].move[j];Poly *r=T+x->t;
  for(int k=0;k<8;k++){
   int v=r->F[k];
   if((v&x->quad)==v){x->out|=1<<k;continue;}
   int q=0;while(q<8&&T[p].F[q]!=v)q++;
   assert(q<8);
   for(int u=0;u<256;u++)x->rise[u]|=((u>>q)&1)<<k;
  }
  assert(pc(x->out)==2);
  for(int k=0;k<7;k++)if(x->in&T[p].move[k].in)x->touch|=1<<k;
}
}
static void visit(int p,int s,U used,int budget,int n,U blocked){
 ++counts[n][budget];Poly *cur=&T[p];
 if(!n){
  if(cur->cost[s]<=budget){++hits;{
   printf("0");
   for(int j=0;j<10;j++){
    int e=(1<<j)|(1<<((j+1)%10));
    printf(" %d %d",4096|1024|e,4096|2048|e);
   }
   for(int j=0;j<8;j++)printf(" %d %d",1024|T[start].F[j],2048|T[p].F[j]);
   for(int i=depth;i>0;i--)printf(" %d",path[i]);putchar('\n');
  }}
  return;
 }

 for(int j=0;j<7;j++){
  Step *x=&cur->move[j];
  if(used&bt(x->dst))continue;
  if(blocked&bt(x->src))continue;
  U allowed=blocked;
  for(int h=x->touch;h;h&=h-1)allowed&=~bt(cur->move[lo(h)].src);
  blocked|=bt(x->src);
  path[n]=x->quad;
  int v=x->rise[s],mask=x->in&s,successful=(mask==0||mask==x->in);
  int take=successful?(mask?0:x->out):-1;
  U mod=used|bt(x->dst);
  if(successful)visit(x->t,v|take,mod,budget,n-1,allowed);
  if(budget>2){
   for(int u=x->out;;u=(u-1)&x->out){
    if(u!=take)visit(x->t,v|u,mod,budget-1,n-1,allowed);
    if(u==0)break;
   }
  }
 }
}
int main(int argc,char **argv){
 missing=atoi(argv[1])-1;limit=atoi(argv[2]);depth=28-missing;
 int max=1430;assert(missing==3||missing==6);
 init();
 for(int p=0;p<max;p++)if(T[p].rep){
  for(int s=0;s<256;s++)if(2*T[p].cost[s]<=limit){
   start=p;visit(p,s,T[p].initial,limit-T[p].cost[s],depth,0);
  }
 }
 long long ends=counts[0][2]+counts[0][3]+counts[0][4];
 fprintf(stderr,"decagon %lld %lld %lld %lld\n",counts[depth][3],counts[depth][4],ends,hits);
 return 0;
}
