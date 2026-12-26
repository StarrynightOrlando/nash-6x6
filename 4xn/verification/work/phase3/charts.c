/* Neighbourly charts. Delete one point from a complete simplicial
   four-polytope by finding all 4-cliques of its stacked vertex link.
   Compare all nine-point bases up to isomorphism by rooting flags. */
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <assert.h>
#include <string.h>
#ifdef NDEBUG
#error assertions required
#endif
typedef uint16_t M;
typedef uint64_t U;
typedef __uint128_t V;
#define b(x) (1u<<(x))
#define B(x) ((U)1<<(x))
#define each(i,x) for(unsigned i=(x);i;i&=i-1)
#define ix(x) __builtin_ctz(x)
#define pc(x) __builtin_popcount(x)
static unsigned char in[2048],ord[2048];
static int sizes[2048];
static int coords[2048][4];
typedef struct {U lo,hi,c1,c2;uint32_t a,b;} Row;
static FILE *out;
static long long counts[6];
static inline int cmp(const void *x,const void *y){return *(const M*)x-*(const M*)y;}
/* Enumerate a stacked ball by peeling vertices of degree three. */
static int removePt(M *in0,int n,int v,int vertices,M *dest){
 unsigned adj[12]={0},labels=0;int len=0;
 for(int i=0;i<n;i++){
  unsigned f=in0[i];if(!(f&b(v)))dest[len++]=f;
  else{f^=b(v);labels|=f;
    each(t,f){unsigned a=ix(t);adj[a]|=f^b(a);}
  }
 }
 assert(pc(labels)==vertices-1);
 while(pc(labels)>4){
  int done=0;
  each(t,labels){
   int a=ix(t);unsigned c=adj[a]&labels;
   if(pc(c)!=3)continue;
   each(k,c)assert((adj[ix(k)]&c)==(c^b(ix(k))));
   dest[len++]=b(a)|c;labels^=b(a);done=1;break;
  }
  assert(done);
 }
 each(t,labels)assert((adj[ix(t)]&labels)==(labels^b(ix(t))));
 dest[len++]=labels;
 assert(len==(vertices-1)*(vertices-4)/2);
 return len;
}
static inline int map(unsigned f,const M *r){
 int q=0;each(t,f)q|=r[ix(t)];return q;
}
static inline int map4(unsigned f,const M*r){
 int *h=coords[f];return r[h[0]]|r[h[1]]|r[h[2]]|r[h[3]];
}
static inline M back(unsigned f,const M*r){
 unsigned q=0;each(t,f)q|=r[ix(t)];return q;
}
typedef struct {M perm[11];} Perm;
static int canon(M *Q,int x,int y,Perm *maps,V *key) {
 int edge[2048]={0},sig[11]={0},op[2048]={0},rk[27],best=-1;
 for(int i=0;i<27;i++){
  int f=Q[i];
  each(t,f){
   int j=ix(t);op[f^b(j)]|=b(j);
   each(k,t&(t-1))edge[b(j)|b(ix(k))]++;
  }
 }
 for(int a=0;a<11;a++)if(a!=x&&a!=y)for(int c=0;c<a;c++)if(c!=x&&c!=y){
  int u=edge[b(a)|b(c)];assert(3<=u&&u<=7);sig[a]+=1<<((u-3)*4);sig[c]+=1<<((u-3)*4);
 }
 int nmap=0;V mask=0;
 for(int i=0;i<27;i++){
  int s=0;each(t,Q[i])s+=sig[ix(t)];
  rk[i]=s;if(s>best)best=s;
 }
 for(int i=0;i<27;i++)if(rk[i]==best) {
  unsigned f=Q[i];
  each(a,f)each(k,f^b(ix(a)))if(sig[ix(a)]>=sig[ix(k)])
   each(c,f^b(ix(a))^b(ix(k)))if(sig[ix(k)]>=sig[ix(c)]){
    int h=ix(f^b(ix(a))^b(ix(k))^b(ix(c)));
    if(sig[ix(c)]<sig[h])continue;
    int u[11]={ix(a),ix(k),ix(c),h};M r[11]={0};
    for(int j=0;j<4;j++)r[u[j]]=b(j);
    int w=4;
    while(w<9){
     int old=w;
     for(int l=2;l<w&&w<9;l++)for(int j=1;j<l&&w<9;j++)for(int v=0;v<j&&w<9;v++){
       unsigned p=op[b(u[l])|b(u[j])|b(u[v])];if(!p)continue;
       int v1=ix(p),v2=ix(p^b(v1));
       if((r[v1]!=0)==(r[v2]!=0))continue;
       int z=r[v1]?v2:v1;r[z]=b(w);u[w++]=z;
     }
     assert(w>old);
    }
    V m=0;
    for(int j=0;j<27;j++)m|=(V)1<<ord[map4(Q[j],r)];
    if(!nmap||m<mask){nmap=0;mask=m;}
    if(m==mask){memcpy(maps[nmap++].perm,r,sizeof r);assert(nmap<=648);}
   }
 }
 assert(nmap);*key=mask;
 return nmap;
}
static void output(M *A,M *C,M *Q,int x,int y,int store){
 Perm maps[648];V mask;
 int count=canon(Q,x,y,maps,&mask);
 counts[1]++;counts[2]+=count;
 for(int p=0;p<count;p++){
  M *r=maps[p].perm,iv[11];
  for(int j=0;j<11;j++)if(j!=x&&j!=y)iv[ix(r[j])]=b(j);
  Row row={(U)mask,(U)(mask>>64),0,0,0,0};
  uint8_t active[512]={0};
  for(int s=0;s<2;s++){
   int z=s?y:x,t=s?x:y;
   M *block=s?C:A,faces[35];r[z]=512;r[t]=0;iv[9]=b(z);
   memset(active,0,sizeof active);
   for(int j=0;j<35;j++){
    int g=map4(block[j],r);faces[j]=g;
    if(g<512)active[g]=1;
   }
   qsort(faces,35,sizeof(M),cmp);
   uint32_t removed=0;int idx0=0;
   for(int j=0;j<512;j++)if(pc(j)==4&&((mask>>ord[j])&1)){
    if(!active[j])removed|=b(idx0);idx0++;
   }
   assert(idx0==27&&pc(removed)==6);
   U cond=0;
   for(int j=0;j<35;j++)if(!in[back(faces[j],iv)])cond|=B(j);
   assert(__builtin_popcountll(cond)==7);
   if(!s){row.a=removed;row.c1=cond;}else{row.b=removed;row.c2=cond;}
  }
  if(store){assert(fwrite(&row,sizeof(row),1,out)==1);}
 }
}
int main(int argc,char**argv){
 assert(argc>=2);out=fopen(argv[1],"wb");assert(out);
 int k=0;
 for(int i=0;i<2048;i++)if(pc(i)==4){
  int w=0;each(t,i)coords[i][w++]=ix(t);
  if(i<512)ord[i]=k++;
 }
 assert(k==126&&sizeof(Row)==40);
 char line[1024];int lim=argc>=3?atoi(argv[2]):20000;
 while(fgets(line,sizeof line,stdin)&&counts[0]<lim){
  char *p=line;strtol(p,&p,10);
  M F[44],lst[11][35];memset(in,0,sizeof in);
  for(int i=0;i<44;i++){int v=strtol(p,&p,10);assert(pc(v)==4&&v<2048);F[i]=v;in[v]=1;}
  for(int j=0;j<11;j++)removePt(F,44,j,11,lst[j]);
  for(int x=0;x<11;x++)for(int y=x+1;y<11;y++){
   M Q[27],R[27];
   removePt(lst[y],35,x,10,Q);removePt(lst[x],35,y,10,R);
   qsort(Q,27,sizeof(M),cmp);qsort(R,27,sizeof(M),cmp);assert(!memcmp(Q,R,sizeof Q));
   output(lst[y],lst[x],Q,x,y,1);
  }
  counts[0]++;
 }
 fprintf(stderr,"11-bases %lld pairs %lld canonical frames %lld\n",counts[0],counts[1],counts[2]);fclose(out);return 0;
}
