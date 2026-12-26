/* Missing path P4 or triangle: its two middle or any two vertices are
   nonadjacent, have degree 10, and cover every missing pair.  The 11-point
   base is complete, both patches are disjoint 7-tetrahedron trees.
   If selector=0 impose delta>=2 everywhere.  Other selectors are described
   in coverage.md.  Link with the unmodified bipartite checker library. */
#include <stdio.h>
#include <stdint.h>
#include <string.h>
#include <stdlib.h>
#include <assert.h>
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
typedef struct {U patch,par,d[10],f[10];unsigned d3,odd,hide,vodd,v3,pend;} Item;
static unsigned cell[44],op[2048],N,D,edgeid[2048],edge[55],tr[44][4];
static U adj[44],all,star[55],vstar[11],vbit[11],par;
static int en,cap,goal,nomiss,offset,selector;
static Item R[LIM];
static long long cnt[15];
static int cost(int t,int o){
 int z=(t+1)/2,y=(o+3)/4;if(z<y)z=y;
 return z>1?z-1:0;
}
static void add(U w,int labels){
 assert(en<LIM);
 Item *a=&R[en];
 a->patch=w;a->vodd=a->v3=0;
 for(unsigned i=0;i<11;i++){
  int z=pc(w&vstar[i]);if(z&1)a->vodd|=b(i);if(z==1)a->v3|=b(i);
 }
 a->d3=pc(a->v3);a->odd=pc(a->vodd);a->hide=2047^labels;
 a->pend=cost(a->d3,a->odd);
 if(selector==0&&a->pend>(unsigned)offset)return;
 a->par=0;memset(a->d,0,sizeof a->d);memset(a->f,0,sizeof a->f);
 for(int i=0;i<55;i++){
  U e=star[i];int x=pc(e&w),g=x?2-x:0;
  if(x&1)a->par|=b(i);
  if(e){
    int h=pc(e)+g;
    assert(h>=3&&h<=10&&g>=-6&&g<=1);
    a->d[1-g]|=b(i);a->f[h-2]|=b(i);
  }
 }
 en++;
}
static void grow(U w,U front,U blocked,unsigned labels,unsigned t){
 if(t==D){add(w,labels);return;}
 while(front){
  int i=ix(front);front^=b(i);blocked|=b(i);
  unsigned v=cell[i]&~labels;if(!v)continue;
  grow(w|b(i),front|(adj[i]&~blocked),blocked,labels|v,t+1);
 }
}
static void emit(U x,U y){
 int n=0;each(t,all^(x|y))F[n++]=cell[ix(t)];
 for(int h=0;h<2;h++){
  U w=h?y:x;
  each(t,w){int j=ix(t);each(k,adj[j]&~w)F[n++]=b(11+h)|(cell[j]&cell[ix(k)]);}
 }
 assert(n==62);screen(n,10);
}
static void join(void){
 cnt[0]++;cnt[1]+=en;
 cnt[2]+=(long long)en*(en-1)/2;
 for(int i=1;i<en;i++){
  Item *a=&R[i];U p=a->par^par;
  int lim=4*cap-a->odd,bud=offset-a->pend;
  for(int j=0;j<i;j++){
   Item *c=&R[j];
   if(a->patch&c->patch)continue;
   if(selector==0&&bud<(int)c->pend)continue;
   cnt[3]++;
   U od=p^c->par; 
   if(pc(od)+(int)c->odd>lim)continue;
   cnt[4]++;
   U th=(a->f[1]&c->d[1])|(a->f[2]&c->d[2])|(a->f[3]&c->d[3])|
     (a->f[4]&c->d[4])|(a->f[5]&c->d[5])|(a->f[6]&c->d[6])|(a->f[7]&c->d[7])|(a->f[8]&c->d[8]);
   if((int)(pc(th)+a->d3+c->d3)>2*cap)continue;
   cnt[5]++;
   int rem=bud-c->pend;
   if(selector==0){
    for(int v=0;v<11;v++){
     int t=pc(th&vbit[v])+!!(a->v3&b(v))+!!(c->v3&b(v));
     int u=pc(od&vbit[v])+!!(a->vodd&b(v))+!!(c->vodd&b(v));
     rem-=cost(t,u);
     if(rem<0)break;
    }
    if(rem<0)continue;
   }
   cnt[6]++;
   emit(a->patch,c->patch);
  }
 }
}
static void setup(void){
 en=0;memset(star,0,sizeof star);memset(vstar,0,sizeof vstar);
 for(unsigned i=0;i<N;i++){
  unsigned f=cell[i];assert(pc(f)==4&&f<2048);
  each(u,f){
   op[f^b(ix(u))]^=i;vstar[ix(u)]|=b(i);
   each(v,u&(u-1))star[edgeid[b(ix(v))|b(ix(u))]]|=b(i);
  }
 }
 par=0;for(int e=0;e<55;e++){int z=pc(star[e]);assert(z>=3);if(z&1)par|=b(e);}
 for(unsigned i=0;i<N;i++){
  adj[i]=0;unsigned f=cell[i];
  each(u,f){
   unsigned t=f^b(ix(u)),j=op[t]^i;
   assert(j<N&&(cell[i]&cell[j])==t);adj[i]|=b(j);
  }
  assert(pc(adj[i])==4);
 }
 for(unsigned i=0;i<N;i++)each(u,cell[i])op[cell[i]^b(ix(u))]=0;
 for(unsigned i=0;i<N;i++){U w=b(i+1)-1;grow(b(i),adj[i]&~w,w,cell[i],1);}
 join();
}
int main(int argc,char **argv){
 assert(argc>=5);
 int bucket=atoi(argv[1]),m=atoi(argv[2]),lim=argc>=6?atoi(argv[5]):1000000000;
 use_init();goal=K=atoi(argv[3]);selector=atoi(argv[4]);
 cap=62-2*K;offset=2*cap-13;N=44;all=b(N)-1;D=7;
 int k=0;
 for(int e=1;e<2048;e++)if(pc(e)==2){edgeid[e]=k;edge[k]=e;each(u,e)vbit[ix(u)]|=b(k);k++;}
 assert(k==55);
 char ln[1024];
 while(fgets(ln,sizeof ln,stdin)){
  char *p=ln;id=(int)strtol(p,&p,10);if(id%m!=bucket)continue;
  for(unsigned i=0;i<N;i++)cell[i]=(unsigned)strtol(p,&p,10);
  assert(!strtol(p,&p,10));
  setup();if(cnt[0]>=lim)break;
 }
 for(int j=0;j<7;j++)fprintf(stderr,"%lld ",cnt[j]);fputc('\n',stderr);
}
