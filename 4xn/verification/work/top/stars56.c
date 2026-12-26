/* All single deletions leaving a neighbourly base with a full projected link.
   Pick the restored edges in increasing order and take the union of their
   complete stars. A proper 3-coloring of the boundary forces these stars
   to cover the patch. No assumption of coherence for candidates is needed. */
#include <stdio.h>
#include <stdint.h>
#include <string.h>
#include <stdlib.h>
#include <assert.h>
#ifdef NDEBUG
#error assertions required
#endif
typedef uint64_t U;
#define each(i,x) for(U i=(x);i;i&=i-1)
#define ix(x) __builtin_ctzll(x)
#define pc(x) __builtin_popcountll(x)
#define b(x) ((U)1<<(x))
static unsigned face[54],corner[4096][4],edges[66],pairid[4096];
static unsigned nbor[54][4],owner[4096];
static U star[66],near[54],ALL;
static int id,sourceS,maxE,minE;
static long long total[21];
static void check(U A,int a){
 int B=pc(A),D=B-a+3,s=a+12-D;
 if(s<a||s>sourceS)return;
 total[4*a+1]++;
 unsigned L=0,X=0;
 each(z,A){L|=face[ix(z)];X^=face[ix(z)];}
 if(X||pc(L)!=D)return;
 total[4*a+2]++;
 U W=0,front=A&-A;
 unsigned out[32],deg[12]={0};
 int n=0;
 while(front){
  U tmp=front;W|=tmp;front=0;
  each(it,tmp){
   int i=ix(it);U link=near[i];
   front|=link&A&~W;
   each(v,link&~A){
    if(n>=2*D-4)return;
    unsigned t=face[i]&face[ix(v)];
    out[n++]=4096|t;
    each(x,t)deg[ix(x)]++;
   }
  }
 }
 if(W!=A||n!=2*D-4)return;
 for(int k=0;k<12;k++)if((L&b(k))&&((deg[k]&1)||deg[k]<4))return;
 int lost=0;
 for(int j=0;j<66;j++)lost+=!(star[j]&~A);
 if(lost!=a)return;
 total[4*a+3]++;
 unsigned degree[4096]={0};
 each(w,ALL^A){
  unsigned f=face[ix(w)];
  each(j,f)each(k,j&(j-1))degree[b(ix(j))|b(ix(k))]++;
 }
 for(int i=0;i<n;i++){
  unsigned f=out[i]&4095;
  each(j,f)each(k,j&(j-1))degree[b(ix(j))|b(ix(k))]++;
 }
 int deep=0;
 for(int j=0;j<66;j++)deep+=degree[edges[j]]==3;
 if(deep>2*(9-s))return;
 total[4*a+4]++;
 printf("%d",id);
 each(w,ALL^A)printf(" %u",face[ix(w)]);
 for(int j=0;j<n;j++)printf(" %u",out[j]);
 putchar('\n');
}
static void run(void){
 memset(star,0,sizeof star);
 for(int j=0;j<54;j++){
  unsigned v=face[j];assert(v<4096&&pc(v)==4);
  each(a,v){
   unsigned i=b(ix(a));owner[v^i]^=j;
   each(t,a&(a-1))star[pairid[i|b(ix(t))]]|=b(j);
  }
 }
 for(int j=0;j<54;j++){
  unsigned v=face[j];near[j]=0;
  each(a,v){
   unsigned h=owner[v^b(ix(a))]^j;
   assert(h<54 && (v&face[h])==(v^b(ix(a))));
   near[j]|=b(h);
  }
  assert(pc(near[j])==4);
 }
 for(int j=0;j<54;j++)each(t,face[j])owner[face[j]^b(ix(t))]=0;
 /* B=d-3+a=9+2a-s. */
 for(int i=0;i<66;i++){
  U x=star[i];
  if(minE==1&&pc(x)>=11-sourceS)check(x,1);
  if(maxE==1)continue;
  for(int j=0;j<i;j++){
   U y=x|star[j];
   if(minE<=2&&pc(y)>=13-sourceS&&pc(y)<=11)check(y,2);
   if(maxE<=2||pc(y)>9+maxE)continue;
   for(int k=0;k<j;k++){
    U z=y|star[k];
    if(minE<=3&&pc(z)>=15-sourceS&&pc(z)<=12)check(z,3);
    if(maxE<=3||pc(z)>13)continue;
    for(int h=0;h<k;h++){
     U w=z|star[h];if(pc(w)==13)check(w,4);
    }
   }
  }
 }
}
int main(int argc,char**argv){
 int bucket=atoi(argv[1]),n=atoi(argv[2]);
 minE=atoi(argv[3]);maxE=atoi(argv[4]);sourceS=atoi(argv[5]);ALL=b(54)-1;
 assert(1<=minE&&maxE<=sourceS&&sourceS<=4);
 int k=0;
 for(int v=0;v<4096;v++)if(pc(v)==2){edges[k]=v;pairid[v]=k++;}
 char ln[1024];
 while(fgets(ln,sizeof ln,stdin)){
  char *p=ln;id=(int)strtol(p,&p,10);if(id%n!=bucket)continue;
  for(int j=0;j<54;j++)face[j]=(unsigned)strtol(p,&p,10);
  total[0]++;run();
 }
 for(int j=0;j<21;j++)fprintf(stderr,"%lld ",total[j]);
 fputc('\n',stderr);
}

