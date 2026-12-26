#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <assert.h>
#include <string.h>
typedef uint64_t U;
#define b(x) ((U)1<<(x))
#define ix(x) __builtin_ctzll(x)
#define pc(x) __builtin_popcountll(x)
#define one(x) ((x)&(-(x)))
#define each(i,x) for(U i=(x);i;i&=i-1)
#define LOW 0x11111111111ULL
#define EACHEDGE(h,x) for(U h=(x);h;h&=h-1)
enum {LIM=16000, HASH=1<<14};
static int pos[2048],edge[55],N=41,ready;
static U fmask[2048],vweight[2048],cntsum[5][2048],hash[HASH],st[55],base3,baseodd,ends,endsNib,all;
static unsigned short *F;
extern void pass(int row,int *arr);
extern void activate(void);
static unsigned id[2048],next[2048];
static U adj[44];
static long long stat[20];
static inline U sums(U mask){
 return cntsum[0][mask&2047]+cntsum[1][(mask>>11)&2047]+cntsum[2][(mask>>22)&2047]+cntsum[3][(mask>>33)&2047]+cntsum[4][mask>>44];
}
static inline U nz(U x){x|=x>>2;return (x|(x>>1))&LOW;}
typedef struct {
 U path,hit,near,odd,th,ho,end;
 int od,len[11];unsigned special,miss;
} P;
static P list[3][LIM];static int L[3];
static void init(void){
 int n=0;
 for(int f=1;f<2048;f++)if(pc(f)==2){pos[f]=n;edge[n++]=f;}
 for(int f=1;f<2048;f++){
  each(z,f){
   vweight[f]|=b(4*ix(z));
   if(pc(f)==4)each(t,z&(z-1))fmask[f]|=b(pos[one(z)|one(t)]);
  }
 }
 for(int i=0;i<5;i++)for(int k=1;k<2048;k++)
  cntsum[i][k]=cntsum[i][k&(k-1)]+vweight[edge[11*i+ix(k)]];
 ready=1;all=b(N)-1;
}
enum {P1=0,P2=1,R1=2};
static unsigned dbl,missing[11],vnum[2048],patchCount[3];
static U vstar[11];
static int mode,row;
static long long counts[6][12];
static const int pp[6][2]={{0,0},{0,1},{0,2},{1,1},{1,2},{2,2}};
static void store(int ty,U A,U parity,U hit,U w,int used,int restored){
 int od=pc(w&LOW);if(od>4)return;
 unsigned miss=2047^used;
 unsigned special=restored|miss;
 if(special&dbl)return;
 if(ty!=R1){
  int h=((A*0x9e3779b97f4a7c15ULL)>>50);
  while(hash[h]){
   if(hash[h]==A)return;
   h=(h+1)&(HASH-1);
  }
  hash[h]=A;
  if(od<2)return;
  if(od==2){
   if(ty==P2||!(w&(8*LOW))||(w&(8*endsNib)))return;
  }
 }
 if(restored)w-=2*vweight[restored];
 U th=LOW^nz(w^LOW);
 if(pc(th)>2)return;
 assert(L[ty]<LIM);
 P*q=list[ty]+L[ty]++;
 q->path=A;q->hit=hit;q->odd=parity;q->od=od;
 q->th=th;q->ho=w&LOW;q->special=special;q->miss=miss;
 U near=0;
 each(t,hit){
  U tail=st[ix(t)]&~A;if(tail&&!(tail&(tail-1)))near|=one(t);
 }
 q->near=near;
 for(int j=0;j<11;j++)q->len[j]=((w>>(4*j))&15)+(used&b(j)?2:0);
}
static int allow1,allow2,allowr;
static void path(int a,int c,int d,int used,int depth,int start,U A,U parity,U hit,U w){
 int frontier=a|c|d;
 int t=next[frontier]&~used;
 if(!t)return;
 int face=frontier|t,n=id[face];
 A|=b(n);parity^=fmask[face];hit|=fmask[face];w+=vweight[face];
 if(depth==7){if(n>start)store(P1,A,parity,hit,w,used|t,0);return;}
 if(depth==6){
  if(allow2&&n>start)store(P2,A,parity,hit,w,used|t,0);
  if(!allow1)return;
 }
 path(c,d,t,used|t,depth+1,start,A,parity,hit,w);
 path(t,a,c,used|t,depth+1,start,A,parity,hit,w);
}
static int aroot;
static void ring(U A,U frontier,U blocked,int used,int depth,U parity,U hit,U w,U leaves,U branching){
 if(depth==9){
  unsigned odd=0,h=0;
  if(pc(w&LOW)>4)return;
  if(pc(leaves)==2){
   each(v,w&LOW)odd|=1u<<(ix(v)/4);
   int f=F[ix(leaves)],g=F[ix(leaves&(leaves-1))];
   if(pc(odd)==2){if(!(f&g))return;}
   else if(pc(odd)==4){
    if(pc(f&odd)<2||pc(g&odd)<2||((f|g)&odd)!=odd)return;
   }else return;
  }
  store(R1,A,parity,hit,w,used,aroot);return;
 }
 while(frontier){
  int j=ix(frontier);frontier^=b(j);blocked|=b(j);
  unsigned w0=F[j]&~used;
  if(!w0)continue;
  U prev=adj[j]&A;
  assert(pc(w0)==1&&pc(prev)==1);
  U lf=(leaves&~prev)|b(j);if(pc(lf)>2)continue;
  U br=branching;
  if(!(prev&leaves)){
   if(br&&!(br&prev)&&!(br&adj[ix(prev)]))continue;
   br|=prev;
  }
  ring(A|b(j),frontier|(adj[j]&~blocked),blocked,used|w0,depth+1,parity^fmask[F[j]],hit|fmask[F[j]],w+vweight[F[j]],lf,br);
 }
}
static void rings(void){
 for(int i=0;i<55;i++){
  U A=st[i];if(!A||edge[i]&dbl)continue;
  U front=0,par=0,hit=0,w=0;unsigned used=0;
  each(t,A){
   unsigned f=F[ix(t)];used|=f;
   front|=adj[ix(t)];par^=fmask[f];hit|=fmask[f];w+=vweight[f];
  }
  if(pc(used)!=pc(A)+2)continue;
  aroot=edge[i];
  ring(A,front&~A,A,used,pc(A),par,hit,w,0,0);
 }
}
static void emit(P*p,P*q,long long *cnt){
 int z=0,R[66];U rem=all^p->path^q->path;
 each(j,rem)R[z++]=F[ix(j)];
 for(int h=0;h<2;h++){
  U x=h?p->path:q->path;
  each(it,x){
   int i=ix(it);each(t,adj[i]&~x)R[z++]=b(11+h)|(F[i]&F[ix(t)]);
  }
 }
 assert(z==61);
 pass(row,R);
}
static int check_detail(P*p,P*q,U d,U o,U bad){
 unsigned high=dbl|(p->special&ends)|(q->special&ends)|(p->special&q->special);
 if((p->special&q->special)&ends)return 0;
 each(t,high){
  int v=ix(t);
  if(bad&b(4*v))continue;
  if(((d>>(4*v))&15)!=2||((o>>(4*v))&15)!=4)return 0;
  if(p->len[v]+q->len[v]>11)return 0;
 }
 return 1;
}
static void pair(int x,int y,int c){
 long long *cnt=counts[c];cnt[0]++;
 cnt[1]+=L[x];cnt[2]+=L[y];
 for(int i=0;i<L[x];i++){
  P*p=list[x]+i;
  U m0=base3&~p->hit,o0=baseodd^p->odd;
  int lim=14-pc(p->th);
  int max=x==y?i:L[y];
  cnt[3]+=max;
  for(int j=0;j<max;j++){
   P*q=list[y]+j;
   if(p->path&q->path)continue;
   cnt[4]++;
   U od=o0^q->odd;
   if(pc(od)+p->od+q->od>28)continue;
   U d3=((m0|p->near)&~q->hit)|(q->near&~p->hit);
   if(pc(d3)+pc(q->th)>lim)continue;
   cnt[5]++;
   U dd=sums(d3)+p->th+q->th;
   U o=sums(od)+p->ho+q->ho;
   U bad=(((dd+(5*LOW))|(o+(3*LOW))|dd|o)&(8*LOW))>>3;
   if(pc(bad)>1)continue;
   cnt[6]++;
   if(!check_detail(p,q,dd,o,bad))continue;
   cnt[7]++;
   emit(p,q,cnt);
  }
 }
}
static void process(unsigned short *F0){
 stat[0]++;F=F0;
 if(!ready)init();
 memset(st,0,sizeof st);
 for(int j=0;j<N;j++){
  int x=F[j];id[x]=j;
  each(t,x){int tri=x^one(t);next[tri]|=one(t);}
  each(t,fmask[x])st[ix(t)]|=b(j);
 }
 ends=0;base3=0;baseodd=0;dbl=0;
 for(int j=0;j<55;j++){
  int h=pc(st[j]);
  if(!h){dbl|=ends&edge[j];ends|=edge[j];}
  if(h==3)base3|=b(j);
  if(h&1)baseodd|=b(j);
 }
 endsNib=vweight[ends];
 memset(L,0,sizeof L);memset(hash,0,sizeof hash);
 for(int i=0;i<N;i++){
  int x=F[i];adj[i]=0;
  each(v,x){
   int r=x^one(v);
   adj[i]|=b(id[r|(next[r]^one(v))]);
   if(allow1||allow2)each(u,r){
    int h=r^one(u);int a=one(h),d=h^a;
    path(a,one(u),d,x,1,i,b(i),fmask[x],fmask[x],vweight[x]);
   }
  }
  assert(pc(adj[i])==4);
 }
 for(int j=0;j<N;j++)each(t,F[j])next[F[j]^one(t)]=0;
 if(allowr)rings();
 for(int k=0;k<6;k++)if((mode>>k)&1)pair(pp[k][0],pp[k][1],k);
}
int main(int argc,char **argv){
 activate();mode=atoi(argv[1]);int lim=argc>2?atoi(argv[2]):99999999;
 for(int j=0;j<6;j++)if((mode>>j)&1){
  for(int k=0;k<2;k++){
   int ty=pp[j][k];if(ty==P1)allow1=1;if(ty==P2)allow2=1;if(ty==R1)allowr=1;
  }
  N=j==0?41:j<=2?42:43;
 }
 char line[1024];unsigned short buf[44];
 while(fgets(line,sizeof line,stdin)&&lim-->0){
  char *p=line;row=(int)strtol(p,&p,10);int n=0;
  for(;;){int f=(int)strtol(p,&p,10);if(!f)break;buf[n++]=f;}
  assert(n==N);process(buf);
 }
 for(int j=0;j<6;j++)if((mode>>j)&1){
  fprintf(stderr,"%d",j);for(int h=0;h<8;h++)fprintf(stderr," %lld",counts[j][h]);fputc(10,stderr);
 }
}
