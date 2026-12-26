/* Exhaustive base records on eleven labels with k disjoint missing pairs.
   Usage: matching11 k < data/ten.txt > matching-k.txt
   k is 1, 2 or 3. See matching11.md for coverage and relabeling. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <assert.h>
#ifdef NDEBUG
#error keep assertions enabled
#endif
typedef uint64_t U;
#define b(x) ((U)1<<(x))
#define ix(x) __builtin_ctzll(x)
#define pc(x) __builtin_popcountll(x)
#define one(x) ((x)&(-(x)))
#define each(i,x) for(U i=(x);i;i&=i-1)
static unsigned cell[36],op[2048],pairlist[8192][6],edges[78],B[44],F[65],tri[8192][4];
static U adj[36],ALL,star[2048],dg[1024];
static int n,m,row,t0;
static long long cnt[4][8];
static int Q;
extern void accept(unsigned *B,U *star);
extern void finish(void);
static int force;
static void check(U A,int R){
 cnt[t0][0]++;
 int N=0;each(w,ALL^A)B[N++]=cell[ix(w)];
 each(w,A){int i=ix(w);each(j,adj[i]&~A)B[N++]=1024|(cell[i]&cell[ix(j)]);}
 m=N;assert(m==44-Q+R);
 for(int j=0;j<55;j++)star[edges[j]]=0;
 for(int j=0;j<m;j++)for(int l=0;l<6;l++)star[pairlist[B[j]][l]]|=b(j);
 int miss[11]={0},missing=0;
 for(int h=0;h<55;h++){
  int e=edges[h],k=pc(star[e]);if(k<3&&k>0)return;
  if(!k)missing++;
  if(!k)each(j,e)if(++miss[ix(j)]>1)return;
 }
 if(missing!=Q)return;
 cnt[t0][1]++;accept(B,star);

}
static void grow(U A,U frontier,U blocked,int used,int depth,int max,int R){
 if(depth==max){if(!(force&~used))check(A,R);return;}
 while(frontier){
  int j=ix(frontier);frontier^=b(j);blocked|=b(j);
  unsigned w=cell[j]&~used;
  if(!w)continue;
  assert(pc(w)==1);
  grow(A|b(j),frontier|(adj[j]&~blocked),blocked,used|w,depth+1,max,R);
 }
}
static void trees(int d,int R){
 for(int i=0;i<n;i++){U stop=b(i+1)-1;
  grow(b(i),adj[i]&~stop,stop,cell[i],1,d-3,R);}
}
static void rings(int d,int R){
 for(int i=0;i<45;i++){
  U base=dg[edges[i]],around=0;
  if(!base||pc(base)>d-2)continue;
  unsigned v=0;each(z,base){around|=adj[ix(z)];v|=cell[ix(z)];}
  assert(pc(v)==pc(base)+2);
  grow(base,around&~base,base,v,pc(base),d-2,R);
 }
}
static void run(void){
 memset(dg,0,sizeof dg);
 for(int i=0;i<n;i++){
  int f=cell[i];
  for(int j=0;j<4;j++)op[tri[f][j]]^=i;
  for(int j=0;j<6;j++)dg[pairlist[f][j]]|=b(i);
 }
 for(int i=0;i<n;i++){
  int f=cell[i];adj[i]=0;
  for(int j=0;j<4;j++)adj[i]|=b(op[tri[f][j]]^i);
  assert(pc(adj[i])==4);
 }
 for(int i=0;i<n;i++)for(int j=0;j<4;j++)op[tri[cell[i]][j]]=0;
 ALL=b(n)-1;
 force=0;
 for(int h=0;h<45;h++)if(!dg[edges[h]]){
  if(force&edges[h])return;
  force|=edges[h];
 }
 if(n==36-Q){t0=0;trees(9,0);}
 if(n==37-Q){t0=1;rings(9,0);}

}
int main(int argc,char**argv){
 assert(argc==2);Q=atoi(argv[1]);assert(1<=Q&&Q<=3);
 int k=0;
 for(int f=0;f<8192;f++){
  if(pc(f)==2)edges[k++]=f;
  if(pc(f)==4){
   int a=0,c=0;each(j,f){tri[f][c++]=f^one(j);each(z,j&(j-1))pairlist[f][a++]=one(j)|one(z);}
  }
 }
 char ln[1024];
 while(fgets(ln,sizeof ln,stdin)){
  char *p=ln;row=(int)strtol(p,&p,10);n=0;

  for(;;){int f=(int)strtol(p,&p,10);if(!f)break;cell[n++]=f;}
  if(n==36-Q||n==37-Q)run();
 }
 finish();for(int t=0;t<2;t++){fprintf(stderr,"%d",t);for(int k=0;k<2;k++)fprintf(stderr," %lld",cnt[t][k]);fputc('\n',stderr);}
}

enum {H=1<<22};
typedef struct {U hash;uint16_t cell[43];} Record;
static Record *table;
static long long total,unique,collisions,nskip;
static U rot(U x){x^=x>>27;x*=0xacd58fffc348e08bULL;x^=x>>23;return x;}
static unsigned short F0[43];

static int cmp(const void *p,const void *q){return *(const uint16_t*)p-*(const uint16_t*)q;}
void accept(unsigned *B,U *st){
 if(!table)table=calloc(H,sizeof(Record));assert(table);
 total++;
 U inv[11]={0},q[11]={0};
 for(int i=0;i<11;i++)for(int j=0;j<i;j++){
  int h=pc(st[b(i)|b(j)]);
  inv[i]+=b(5*h);inv[j]+=b(5*h);
 }
 for(int i=0;i<11;i++)for(int j=0;j<i;j++){
  int h=pc(st[b(i)|b(j)]);
  q[i]+=rot(inv[j]^b(h));q[j]+=rot(inv[i]^b(h));
 }
 int p[11];U hash=0;
 for(int i=0;i<11;i++){
  hash+=rot(q[i]);int j=i;
  while(j>0&&q[p[j-1]]>q[i]){p[j]=p[j-1];j--;}
  p[j]=i;
 }
 int a[11];for(int i=0;i<11;i++)a[p[i]]=b(i);
 for(int j=0;j<m;j++){
  int v=0;each(k,B[j])v|=a[ix(k)];F0[j]=v;
 }
 qsort(F0,m,sizeof(uint16_t),cmp);
 int t=hash&(H-1);
 while(table[t].cell[0]){
  if(table[t].hash==hash&&!memcmp(F0,table[t].cell,sizeof F0))return;
  collisions++;t=(t+1)&(H-1);
 }
 table[t].hash=hash;memcpy(table[t].cell,F0,sizeof F0);unique++;
 assert(unique<3*H/4);
 printf("%lld",unique-1);
 for(int j=0;j<m;j++)printf(" %d",F0[j]);
 putchar('\n');
}
void finish(void){fprintf(stderr,"seen %lld retained %lld occupied-slots %lld\n",total,unique,collisions);}
