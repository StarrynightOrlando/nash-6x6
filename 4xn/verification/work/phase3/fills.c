/* Given each even link, assign at most five interior edges. Complete
   boundary triangles by adding a fourth vertex. Close interior triangles
   in pairs. A dual connected ball is covered by this search. */
#include <stdio.h>
#include <stdint.h>
#include <assert.h>
#include <string.h>
#include <stdlib.h>
#ifdef NDEBUG
#error assertions required
#endif
#define BIT(i) (1u<<(i))
#define EACH(x,A) for(unsigned x=(A);x;x&=x-1)
#define first(x) __builtin_ctz(x)
#define pc(x) __builtin_popcount(x)
static unsigned ed[70],under[4096][4],nodes[4096][4],L[20],B[4096],S[4096],fill[4096],R[18],pick[10],ok[4096];
static int d,NT,count,k,cap,T,idx,nd,chosen;
static unsigned adj[12];
static long long stats[10];
static int inside[4096]; /* number of incident assigned tetrahedra for each interior edge */
static unsigned choices(int f) {
 unsigned *h=nodes[f];
 return adj[h[0]]&adj[h[1]]&adj[h[2]];
}
static void search(int m,int *pending,int n){
 if(!n){
  if(m!=T)return;
  for(int j=0;j<k;j++)if(inside[pick[j]]<3)return;
  stats[3]++;
  printf("%d %d %d",idx,d,k);for(int j=0;j<k;j++)printf(" %u",pick[j]);
  for(int j=0;j<T;j++)printf(" %u",R[j]);puts("");return;
 }
 if(m==T||n>4*(T-m))return;
 int q=0,best=13;
 unsigned take=0;
 for(int i=0;i<n;i++){
  unsigned f=pending[i],a=0;
  EACH(x,choices(f)){
   unsigned y=f|BIT(first(x));if(fill[y])continue;
   unsigned *h=under[y];
   if(S[h[0]]==2||S[h[1]]==2||S[h[2]]==2||S[h[3]]==2)continue;
   a|=BIT(first(x));
  }
  int b=pc(a);
  if(!b)return;
  if(b<best){q=i;best=b;take=a;}
 }
 int f=pending[q];
 EACH(w,take){
  unsigned y=f|BIT(first(w));
  R[m]=y;fill[y]=1;
  for(int j=0;j<k;j++)if((pick[j]&y)==pick[j])inside[pick[j]]++;
  int next[64];int left=0;
  for(int i=0;i<n;i++)if((pending[i]&y)!=pending[i])next[left++]=pending[i];
  for(int j=0;j<4;j++){
   int u=under[y][j];
   if(S[u]==0)next[left++]=u;
   S[u]++;
  }
  search(m+1,next,left);
  for(int j=0;j<4;j++)S[under[y][j]]--;
  fill[y]=0;
  for(int j=0;j<k;j++)if((pick[j]&y)==pick[j])inside[pick[j]]--;
 }
}
void attempt(int r,int p){
 if(r==k){
  stats[0]++;
  for(int j=0;j<NT;j++)if(!choices(L[j]))return;
  stats[1]++;
  /* link of an interior edge contains a cycle, hence has at least 3 vertices */
  for(int j=0;j<k;j++){
   unsigned x=pick[j];
   unsigned a=adj[first(x)]&adj[first(x&(x-1))];
   if(pc(a)<3)return;
   int t=0;
   EACH(v,a)t+=pc(a&adj[first(v)])>=2;
   if(t<3)return;
  }
  stats[2]++;
  int P[20];for(int j=0;j<NT;j++)P[j]=L[j];search(0,P,NT);
  return;
 }
 for(int i=p;i<=nd-(k-r);i++){
  int x=ed[i],a=first(x),b=first(x&(x-1));pick[r]=x;
  adj[a]|=BIT(b);adj[b]|=BIT(a);
  attempt(r+1,i+1);
  adj[a]^=BIT(b);adj[b]^=BIT(a);
 }
}
int main(int argc,char**argv){
 cap=atoi(argv[1]);
 for(int i=1;i<4096;i++)if(pc(i)<=4){int j=0;EACH(v,i){nodes[i][j]=first(v);under[i][j++]=i^BIT(first(v));}}
 while(scanf("%d",&d)==1){
  idx++;
  NT=2*d-4;nd=0;
  memset(S,0,sizeof S);memset(adj,0,sizeof adj);
  for(int j=0;j<NT;j++){
   assert(scanf("%u",&L[j])==1);S[L[j]]=1;
   EACH(v,L[j])adj[first(v)]|=L[j]^BIT(first(v));
  }
  for(int a=0;a<d;a++)for(int b=0;b<a;b++)if(!(adj[a]&BIT(b)))ed[nd++]=BIT(a)|BIT(b);
  for(k=1;k+12-d<=cap;k++){
   memset(stats,0,sizeof stats);
   T=d+k-3;
   attempt(0,0);
   fprintf(stderr,"id=%d d=%d k=%d %lld %lld %lld %lld\n",idx,d,k,stats[0],stats[1],stats[2],stats[3]);
  }
 }
}
