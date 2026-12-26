/* Reconstruct a matching of missing pairs.  No missing-pair endpoint
   restores any missing edge. Insert a nonadjacent pair of labels over
   eleven. Each patch is a spanning tree of eight tetrahedra. */
#include <stdio.h>
#include <stdlib.h>
#include <assert.h>
#include <stdint.h>
#include <string.h>
#ifdef NDEBUG
#error assertions required
#endif
typedef uint64_t U;
#define b(x) ((U)1<<(x))
#define ix(x) __builtin_ctzll(x)
#define pc(x) __builtin_popcountll(x)
#define each(i,x) for(U i=(x);i;i&=i-1)
#define LO 0x11111111111ULL
#define LIM 60000
extern int K,id,F[72];extern void use_init(void);extern void screen(int,int);
static U adj[44],all,star[55],vstar[11],vnum[2048],epair[2048],tval[5][2048],odd0,d30,ends,numEnds;
static unsigned T[44],e[55],idx[2048],op[2048],link[11][11];
static int N,s,cap,extra,permit,budget,skip;
typedef struct {U patch,par,hit,near,odd,three;int cost,totodd,tot3;} Item;
static Item R[LIM];
static unsigned char tested[11][2048];
static int nr;
static long long cnt[16];
static inline U nz(U x){x|=x>>2;return (x|(x>>1))&LO;}
static inline U sum(U x){return tval[0][x&2047]+tval[1][x>>11&2047]+tval[2][x>>22&2047]+tval[3][x>>33&2047]+tval[4][x>>44];}
static inline int tight(int v,unsigned set){
 /* The two triangulations about the edge v-x use disjoint diagonal sets.
    Hence these k old labels induce 3k-6 edges in the old link of v. */
 unsigned char *p=&tested[v][set];if(*p)return *p==2;
 int count=0;each(t,set)count+=pc(set&link[v][ix(t)]);
 int ok=count==6*pc(set)-12;
 *p=1+ok;return ok;
}
static inline void add(U w,U par,U hit,U sizes){
 cnt[1]++;
 U three=LO^nz(sizes^LO),odd=sizes&LO;
 int q=pc(three),a=pc(odd);
 int h=(q-1)/2,y=(a+3)/4-1;if(y>h)h=y;
 if(h>permit)return;
 cnt[2]++;
 if(!skip){
  each(u,ends){
   int v=ix(u);U f=w&vstar[v];if(!(f&(f-1)))continue;
   unsigned set=0;each(t,f)set|=T[ix(t)];
   if(!tight(v,set^b(v)))return;
  }
 }
 cnt[3]++;
 U near=0;
 each(t,hit){
  U tail=star[ix(t)]&~w;assert(tail);
  if(!(tail&(tail-1)))near|=b(ix(t));
 }
 assert(nr<LIM);
 R[nr++]=(Item){w,par,hit,near,odd,three,h,a,q};
}
static void grow(U w,U front,U blocked,unsigned labels,U par,U hit,U sizes,int depth){
 while(front){
  int i=ix(front);front^=b(i);blocked|=b(i);unsigned f=T[i];
  if(!(f&~labels))continue;
  if(depth==7)add(w|b(i),par^epair[f],hit|epair[f],sizes+vnum[f]);
  else grow(w|b(i),front|(adj[i]&~blocked),blocked,labels|f,par^epair[f],hit|epair[f],sizes+vnum[f],depth+1);
 }
}
static void output(U w,U z,U th,U od){
 int j=0;
 each(v,all^(w|z))F[j++]=T[ix(v)];
 for(int h=0;h<2;h++){
  U m=h?w:z;
  each(t,m){int i=ix(t);each(k,adj[i]&~m)F[j++]=b(11+h)|(T[i]&T[ix(k)]);}
 }
 assert(j==65-s);
#ifdef DEEP
 int num[55]={0};
 for(int i=0;i<j;i++)each(v,epair[F[i]&2047])num[ix(v)]++;
 for(int i=0;i<55;i++){assert(((od>>i)&1)==(num[i]&1));assert(((th>>i)&1)==(num[i]==3));}
#endif
 screen(j,10);
}
static inline void join(void){
 int l=0;
 for(int k=0;k<nr;k++)if(!R[k].cost){Item t=R[l];R[l++]=R[k];R[k]=t;}
 cnt[4]+=l;
 for(int i=0;i<nr;i++){
  Item a=R[i];int max=i<l?i:l;
  cnt[5]+=max;
  U par=odd0^a.par,old=(d30&~a.hit)|a.near;
  int lim=4*cap-a.totodd,lim3=2*cap-a.tot3;
  for(int j=0;j<max;j++){
   Item *c=R+j;
   if(a.patch&c->patch)continue;
   cnt[6]++;
   U od=par^c->par;
   if(pc(od)+c->totodd>lim)continue;
   cnt[7]++;
   U th=(old&~c->hit)|(c->near&~a.hit);
   if(pc(th)+c->tot3>lim3)continue;
   cnt[8]++;
   U d=sum(th)+a.three+c->three,v=sum(od)+a.odd+c->odd;
   U cost=((d+5*LO)|(v+2*LO))&(8*LO);
   cost|=(nz(d^(2*LO))&numEnds)<<3;
   if(pc(cost)>extra-a.cost)continue;
   cnt[9]++;
   U more=((d+3*LO)|(((v>>1)&(7*LO))+3*LO))&(8*LO);
   if(pc(cost)+pc(more)+pc((d+LO)&(8*LO))>extra-a.cost)continue;
   cnt[10]++;
   output(a.patch,c->patch,th,od);
  }
 }
}
static void work(void){
 cnt[0]++;nr=0;
 memset(star,0,sizeof star);memset(vstar,0,sizeof vstar);memset(link,0,sizeof link);
 for(int i=0;i<N;i++){
  unsigned f=T[i];assert(pc(f)==4&&f<2048);
  each(u,f){
   int v=ix(u);op[f^b(v)]^=i;vstar[v]|=b(i);
   each(x,f^b(v))link[v][ix(x)]|=f^b(v)^b(ix(x));
  }
  each(k,epair[f])star[ix(k)]|=b(i);
 }
 ends=0;odd0=d30=0;
 for(int j=0;j<55;j++){
  int x=pc(star[j]);
  if(!x)ends|=e[j];if(x==3)d30|=b(j);if(x&1)odd0|=b(j);
 }
 assert(pc(ends)==2*(s-1));numEnds=vnum[ends];
 each(z,ends)memset(tested[ix(z)],0,2048);
 for(int i=0;i<N;i++){
  adj[i]=0;unsigned f=T[i];each(u,f){
   unsigned t=f^b(ix(u));int j=op[t]^i;assert(j<N&&i!=j&&(T[i]&T[j])==t);
   adj[i]|=b(j);if(j<i)op[t]=0;
  }
 }
 for(int i=0;i<N;i++){
  unsigned f=T[i];U stop=b(i+1)-1;
  grow(b(i),adj[i]&~stop,stop,f,epair[f],epair[f],vnum[f],1);
 }
 join();
}
int main(int argc,char **argv){
 assert(argc>=6);
 int bucket=atoi(argv[1]),m=atoi(argv[2]),lim=argc>=7?atoi(argv[6]):1000000000;
 use_init();K=atoi(argv[3]);s=atoi(argv[4]);skip=atoi(argv[5]);N=45-s;
 cap=65-s-2*K;extra=2*cap-13;permit=extra/s;
 assert(permit==0||permit==1);all=b(N)-1;
 int p=0;for(int f=1;f<2048;f++)if(pc(f)==2){e[p]=f;idx[f]=p++;}
 for(int f=1;f<2048;f++){
  each(v,f){
   vnum[f]|=b(4*ix(v));
   each(c,v&(v-1))epair[f]|=b(idx[b(ix(v))|b(ix(c))]);
  }
 }
 for(int j=0;j<5;j++)for(int k=1;k<2048;k++)tval[j][k]=tval[j][k&(k-1)]+vnum[e[j*11+ix(k)]];
 char ln[1024];
 while(fgets(ln,sizeof ln,stdin)){
  char *p=ln;id=(int)strtol(p,&p,10);if(id%m!=bucket)continue;
  for(int i=0;i<N;i++)T[i]=(unsigned)strtol(p,&p,10);
  assert(!strtol(p,&p,10));work();if(cnt[0]>=lim)break;
 }
 for(int j=0;j<11;j++)fprintf(stderr,"%lld ",cnt[j]);fputc('\n',stderr);
}
