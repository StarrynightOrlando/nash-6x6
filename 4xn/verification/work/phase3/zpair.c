/* Nonadjacent labels x,y in Z. Each has b>=1, a>=1, q>=3.
   Their visible balls are disjoint unions (between the two labels)
   of complete edge stars in the common 11-point base, and are unchanged
   by the presence of the other label. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <assert.h>
#include <string.h>
#ifdef NDEBUG
#error assertions required
#endif
typedef uint64_t U;
#define b(x) ((U)1<<(x))
#define ix(x) __builtin_ctzll(x)
#define pc(x) __builtin_popcountll(x)
#define each(i,x) for(U i=(x);i;i&=i-1)
extern int K,id,F[72];extern void use_init(void);extern void screen(int,int);
#define LIM 60000
typedef struct {U patch,par,hit,near;int q,d;unsigned short tri[18];} Item;
static Item R[LIM];
static unsigned tet[44],op[2048],e[55],eidx[2048],facets[2048][6],labels[55],xorSum[55];
static U adj[44],all,star[55],odd0,d30,mask6[2048];
static int r,n,minS,maxS,mx,rootCount;
static long long cnt[12],out[16][5];
static int qlo=3,firstLimit,baseLimit,minorCount,minorStart;
static void admit(U w,unsigned used,int d,int q,int a){
 cnt[1]++;
 assert(rootCount<LIM);Item *x=R+rootCount;
 x->patch=w;x->q=q;x->d=d;
 U seen=0,todo=w&-w,par=0,hit=0;
 unsigned h[11]={0};int l=0;
 while(todo){
  int i=ix(todo);todo^=b(i);seen|=b(i);todo|=adj[i]&w&~seen;
  par^=mask6[tet[i]];hit|=mask6[tet[i]];
  each(j,adj[i]&~w){
   unsigned t=tet[i]&tet[ix(j)];
   if(l>=2*d-4)return;
   x->tri[l++]=t;
   each(v,t)h[ix(v)]++;
  }
 }
 if(seen!=w||l!=2*d-4)return;
 each(v,used)if(h[ix(v)]<4||(h[ix(v)]&1))return;
 int lost=0;U near=0;
 each(z,hit){
  U tail=star[ix(z)]&~w;
  if(!tail)lost++;
  else if(!(tail&(tail-1)))near|=b(ix(z));
 }
 if(lost!=a)return;
 x->par=par;x->near=near;x->hit=hit;
 rootCount++;cnt[2]++;
}
static void search(int j,int a,U w,unsigned used,unsigned X){
 int can=mx-1-a;
 for(int k=j;k<55;k++){
  if(!star[k])continue;
  U overlap=w&star[k],z=w|star[k];
  int u=a+1,cl=pc(z);if(cl>8+mx-1)continue;
  unsigned v=used|labels[k];int d=pc(v),q=u+12-d;
  if(d==cl-u+3&&q>=qlo&&q<=mx&&d>=6){
   unsigned Y=X^xorSum[k];each(t,overlap)Y^=tet[ix(t)];
   if(Y==0)admit(z,v,d,q,u);
  }
  if(can>1){
   unsigned Y=X^xorSum[k];each(t,overlap)Y^=tet[ix(t)];
   search(k+1,u,z,v,Y);
  }
 }
}
static void combine(void){
 for(int i=1;i<rootCount;i++){
  Item *x=R+i;
  for(int j=0;j<i;j++){
   Item *y=R+j;
   int s=r+x->q+y->q-1;
   if(s<minS||s>maxS||x->patch&y->patch)continue;
   out[s][0]++;
   int cap=65-s-2*K;
   U odd=odd0^x->par^y->par;
   if(pc(odd)>4*cap)continue;
   U th=(d30&~(x->hit|y->hit))|(x->near&~y->hit)|(y->near&~x->hit);
   if(pc(th)>2*cap)continue;
   out[s][1]++;
   unsigned char t[11]={0},o[11]={0};
   each(v,odd)each(k,e[ix(v)])o[ix(k)]++;
   each(v,th)each(k,e[ix(v)])t[ix(k)]++;
   int cost=0;
   for(int v=0;v<11;v++){
    int z=(t[v]+1)/2,d=(o[v]+3)/4;
    cost+=z>d?z:d;
   }
   if(cost>2*cap)continue;
   out[s][2]++;
   int h=0;
   each(v,all^x->patch^y->patch)F[h++]=tet[ix(v)];
   for(int a=0;a<2*x->d-4;a++)F[h++]=2048|x->tri[a];
   for(int a=0;a<2*y->d-4;a++)F[h++]=4096|y->tri[a];
   assert(h==65-s);
#ifdef DEEP
   int nums[55]={0};
   for(int a=0;a<h;a++)each(i,mask6[F[a]&2047])nums[ix(i)]++;
   for(int a=0;a<55;a++){assert(((odd>>a)&1)==(nums[a]&1));assert(((th>>a)&1)==(nums[a]==3));}
#endif
   screen(h,10);
  }
 }
}
static void work(void){
 cnt[0]++;
 memset(star,0,sizeof star);memset(labels,0,sizeof labels);memset(xorSum,0,sizeof xorSum);
 for(int i=0;i<n;i++){
  unsigned f=tet[i];assert(pc(f)==4&&f<2048);
  each(t,f)op[f^b(ix(t))]^=i;
  for(int j=0;j<6;j++){
   int a=facets[f][j];star[a]|=b(i);labels[a]|=f;xorSum[a]^=f;
  }
 }
 odd0=d30=0;int miss=0;
 for(int k=0;k<55;k++){
  int x=pc(star[k]);if(x&1)odd0|=b(k);if(x==3)d30|=b(k);if(!x)miss++;
 }
 assert(miss==r);
 for(int i=0;i<n;i++){
  adj[i]=0;each(t,tet[i]){
   unsigned f=tet[i]^b(ix(t));int j=op[f]^i;assert(j<n&&i!=j&&(tet[j]&tet[i])==f);
   adj[i]|=b(j);if(j<i)op[f]=0;
  }
 }
 rootCount=0;
#ifdef TWO_PASS
 int oldmax=mx;
 mx=(maxS+1-r)/2;
 qlo=3;search(0,0,0,0,0);
 if(!rootCount){mx=oldmax;return;}
 qlo=mx+1;mx=oldmax;
 if(qlo<=mx)search(0,0,0,0,0);
 qlo=3;
#else
 search(0,0,0,0,0);
#endif
 combine();
}
int main(int argc,char **argv){
 assert(argc>=7);
 int bucket=atoi(argv[1]),m=atoi(argv[2]),lim=argc>=8?atoi(argv[7]):1000000000;
 use_init();K=atoi(argv[3]);r=atoi(argv[4]);minS=atoi(argv[5]);maxS=atoi(argv[6]);
 mx=maxS+1-r-3;n=44-r;all=b(n)-1;assert(mx>=3&&maxS<=10);
 int p=0;for(int f=1;f<2048;f++)if(pc(f)==2){e[p]=f;eidx[f]=p++;}
 for(int f=1;f<2048;f++)if(pc(f)<=4){
  int j=0;each(u,f)each(v,u&(u-1)){
   int k=eidx[b(ix(u))|b(ix(v))];facets[f][j++]=k;mask6[f]|=b(k);
  }
 }
 char ln[1024];while(fgets(ln,sizeof ln,stdin)){
  char *p=ln;id=(int)strtol(p,&p,10);if(id%m!=bucket)continue;
  for(int j=0;j<n;j++)tet[j]=(unsigned)strtol(p,&p,10);
  assert(!strtol(p,&p,10));work();if(cnt[0]>=lim)break;
 }
 for(int j=0;j<3;j++)fprintf(stderr,"%lld ",cnt[j]);
 for(int s=minS;s<=maxS;s++)for(int j=0;j<3;j++)fprintf(stderr,"%lld ",out[s][j]);
 fputc('\n',stderr);
 return 0;
}
