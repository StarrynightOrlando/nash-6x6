/* Search projected-full insertions over arbitrary 12-point bases.
   Expected input id facetmask ... . argv: residue modulus base_missing
   final_min final_max. Optional final cap on number of input rows processed.
   Patterns in tmp/words.txt are necessary conditions only. */
#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <assert.h>
#ifdef NDEBUG
#error assertions required
#endif
typedef uint64_t U;
typedef __uint128_t V;
#define b(x) ((U)1<<(x))
#define B(x) ((V)1<<(x))
#define pc(x) __builtin_popcountll(x)
#define pc2(x) (pc(x)+pc((x)>>64))
#define index(x) __builtin_ctzll(x)
#define idx(x) ((U)(x)?index(x):64+index((x)>>64))
#define each(i,x) for(U i=(x);i;i&=i-1)
#define EACH(i,x) for(V i=(x);i;i&=i-1)
typedef struct {int deg,rel,ord,s,next,first;} Node;
typedef struct {U star;unsigned labels;int e,l;} Edge;
static Node trie[4096];static int nodes;
static unsigned F[54],tr[4096],ix[8192],eids[8192][6],ps[66],L[4096][4];
static V masks[66][4],share[66],bylen[11],covering[4096],threes;
static U adj[54],all;
static Edge E[66];
static int id,source,n,lowS,highS,prefix[6];
static long long cnt[6][8],total,visit[8];
void init_patterns(void){
 FILE *g=fopen("tmp/words.txt","r");assert(g);
 int e=0;
 for(unsigned p=1;p<4096;p++)if(pc(p)==2){ps[e]=p;ix[p]=e;E[e].e=p;e++;}
 for(int j=0;j<66;j++)for(int k=0;k<66;k++)if(ps[j]&ps[k])share[j]|=B(k);
 for(unsigned p=1;p<4096;p++)if(pc(p)==4){
  int t=0,q=0;
  each(x,p){
   int v=index(x);L[p][t++]=p^b(v);
   each(y,x&(x-1)){
    int k=ix[b(v)|b(index(y))];eids[p][q++]=k;covering[p]|=B(k);
   }
  }
 }
 int h,a;
 while(fscanf(g,"%d %d",&h,&a)==2){
  int yes=(h+source>=lowS&&h+source<=highS);
  int p=0;
  for(int j=0;j<a;j++){
   int l,r,q;assert(fscanf(g,"%d %d %d",&l,&r,&q)==3);if(!yes)continue;
   int t=trie[p].first;
   while(t && !(trie[t].deg==l&&trie[t].rel==r&&trie[t].ord==q))t=trie[t].next;
   if(!t){
    t=++nodes;assert(nodes<4096);
    trie[t]=(Node){l,r,q,0,trie[p].first,0};trie[p].first=t;
   }
   p=t;
  }
  if(yes)trie[p].s|=1<<(h+source);
 }
 fclose(g);
}
static void candidate(int s,U A,unsigned labels,int a){
 cnt[s][0]++;
 int d=12+a+source-s, budget=2*(9-s);
 if(pc(labels)!=d)return;
 cnt[s][1]++;
 int X=0;each(t,A)X^=F[index(t)];
 if(X)return;
 cnt[s][2]++;
 int t3=0;
 EACH(k,threes){
  int i=idx(k),z=pc(A&E[i].star);
  if(z==0||z==2)t3++;
 }
 if(t3>budget)return;
 cnt[s][3]++;
 int lost=0;
 for(int i=0;i<66;i++){
  if(!E[i].l)continue;
  int r=E[i].l-pc(A&E[i].star);
  if(r==0)lost++;
  if(r==1&&E[i].l>3)t3++;
 }
 if(t3>budget||lost!=a)return;
 cnt[s][4]++;
 unsigned added[32],deg[12]={0};int size=0;
 U open=A&-A,seen=0;
 while(open){
  int j=index(open);U bit=b(j);seen|=bit;open^=bit;open|=adj[j]&A&~seen;
  each(u,adj[j]&~A){
   if(size>=2*d-4)return;
   unsigned t=F[j]&F[index(u)];
   added[size++]=t|4096;
   each(v,t)deg[index(v)]++;
  }
 }
 if(seen!=A||size!=2*d-4)return;
 each(t,labels)if(deg[index(t)]<4||(deg[index(t)]&1))return;
 cnt[s][5]++;
 printf("%d",id);each(v,all^A)printf(" %u",F[index(v)]);
 for(int j=0;j<size;j++)printf(" %d",added[j]);
 putchar('\n');
}
static void visit_node(int node,int depth,U A,unsigned labels,V used){
 visit[depth]++;
 for(int i=trie[node].first;i;i=trie[i].next){
  Node q=trie[i];V m=bylen[q.deg]&~used;
  for(int j=0;j<depth&&m;j++){
   int e=prefix[j];
   m &= masks[e][(q.rel>>(2*j))&3];
   if(q.ord&(1<<j))m&=(~(V)1)<<e;
  }
  EACH(t,m){
   int j=idx(t);U C=A|E[j].star;unsigned D=labels|E[j].labels;
   if(q.s){
    int s=9+2*(depth+1)+source-pc(C);
    if(s>=lowS && s<=highS && q.s&(1<<s))candidate(s,C,D,depth+1);
   }
   if(trie[i].first){prefix[depth]=j;visit_node(i,depth+1,C,D,used|B(j));}
  }
 }
}
static void work(void){
 V co[66]={0};memset(bylen,0,sizeof bylen);all=b(n)-1;
 for(int j=0;j<66;j++){E[j].star=0;E[j].labels=0;}
 for(int i=0;i<n;i++){
  int f=F[i];
  for(int j=0;j<6;j++){
   int e=eids[f][j];E[e].star|=b(i);E[e].labels|=f;co[e]|=covering[f];
  }
  for(int j=0;j<4;j++)tr[L[f][j]]^=i;
 }
 for(int i=0;i<n;i++){
  adj[i]=0;for(int j=0;j<4;j++)adj[i]|=b(tr[L[F[i]][j]]^i);
  assert(pc(adj[i])==4);
 }
 for(int i=0;i<n;i++)for(int j=0;j<4;j++)tr[L[F[i]][j]]=0;
 for(int j=0;j<66;j++){
  int l=pc(E[j].star);E[j].l=l;assert(l==0||(l>=3&&l<=10));
  bylen[l]|=B(j);
  masks[j][0]=~(co[j]|share[j]);masks[j][1]=share[j]&~co[j];
  masks[j][2]=co[j]&~share[j];masks[j][3]=co[j]&share[j];
 }
 assert(pc2(bylen[0])==source);
 threes=bylen[3];
 visit_node(0,0,0,0,0);
}
int main(int argc,char**argv){
 assert(argc>=6);
 int bucket=atoi(argv[1]),m=atoi(argv[2]);source=atoi(argv[3]);lowS=atoi(argv[4]);highS=atoi(argv[5]);int lim=argc>6?atoi(argv[6]):1000000000;
 assert(lowS>=1&&highS<=5&&lowS<=highS);
 init_patterns();
 char line[2048];n=54-source;
 while(fgets(line,sizeof line,stdin)){
  char *p=line;id=(int)strtol(p,&p,10);if(id%m!=bucket)continue;
  for(int j=0;j<n;j++){F[j]=(unsigned)strtol(p,&p,10);assert(F[j]<4096&&pc(F[j])==4);}
  total++;work();if(total>=lim)break;
 }
 fprintf(stderr,"%lld %d",total,nodes);
 for(int j=0;j<5;j++)fprintf(stderr," %lld",visit[j]);
 for(int s=lowS;s<=highS;s++)for(int j=0;j<6;j++)fprintf(stderr," %lld",cnt[s][j]);
 fputc('\n',stderr);
 return 0;
}
