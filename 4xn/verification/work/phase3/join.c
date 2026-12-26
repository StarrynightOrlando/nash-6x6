/* Missing graph 2K2, neither endpoint restores the opposite missing pair.
   Reconstruct by overlapping all four neighbourly subpolytopes on eleven
   vertices. Conditional patch masks are stored for every nine-label chart.
   See the corresponding proof before relying on the count. */
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>
#ifdef NDEBUG
#error assertions required
#endif
typedef uint16_t M;
typedef uint64_t U;
typedef uint32_t W;
#define b(x) ((U)1<<(x))
#define each(i,x) for(U i=(x);i;i&=i-1)
#define ix(x) __builtin_ctzll(x)
#define pc(x) __builtin_popcountll(x)
#define MAXR 350000
#define MAXY 40000
extern void use_init(void);extern void screen(int,int);extern int id,F[72],K;
static unsigned nex,nch;
static M T[27],Star[500][14],P[43],trip[2048][4],edges[55];
static W A[500],old[500];
typedef struct{U a,b;W mask;} Face;
static Face D[MAXR];
static int begin[500][500],stop[500][500];
static U vert[11],edge[55],nb[43],occ[2048];
static int cnt[55],nv[43],edgeid[2048];
static M val[43][6];
#ifdef TIGHT
static M linkOld[11][11];
static unsigned long long atvertex[11];
static int target_cost[11];
static unsigned long long freq[5];
#endif
static long long stats[20];
static int en,goal,distinctEndpoints;
static int Eorder[43][4];
typedef struct{U h,ca,cb;int z,count3,countodd;W outside;M tri[18];signed char gain[55],vlength[11];U toggle;
#ifdef TIGHT
 M around_v[11],broken;
#endif
} Added;
static Added H[MAXY];
#ifdef TIGHT
/* The four odd neighbors of v must be paired in its link if
   the projected deficiency is two. Test in a graph superset of
   the final link by keeping all old labeled triangles. */
static inline unsigned upper(int v,int x,Added *a,Added *c){
 if(x==11)return a->around_v[v];
 if(x==12)return c->around_v[v];
 return linkOld[v][x]|((!!(a->around_v[v]&b(x)))<<11)|((!!(c->around_v[v]&b(x)))<<12);
}
static inline int paired(int v,unsigned set,Added *a,Added *c){
 int h=ix(set);set^=b(h);
 unsigned N=upper(v,h,a,c);
 each(t,set&N){
  unsigned q=set^b(ix(t));int j=ix(q);
  if(upper(v,j,a,c)&q)return 1;
 }
 return 0;
}
#endif
static inline int cmp(const void *x,const void *y){return *(const M*)x-*(const M*)y;}
static inline W expand(W small,W missing){
 /* Deposit bit i in position of ith 1 in ~missing. */
#if __BMI2__
 return __builtin_ia32_pdep_si(small,~missing);
#else
 W z=0;int t=0;
 for(int k=0;k<27;k++)if(!(missing&b(k))){
  if(small&b(t))z|=b(k);t++;
 }
 return z;
#endif
}
static inline W compact(W w,W take){
#if __BMI2__
 return __builtin_ia32_pext_si(w,take);
#else
 W z=0;int t=0;
 each(p,take){if(w&b(ix(p)))z|=b(t);t++;}
 return z;
#endif
}
static void setupBase(int a,int c){
 W oldmask=((1u<<27)-1)^(A[a]|A[c]);
 assert(pc(oldmask)==15);
 int s=0;each(t,oldmask)P[s++]=T[ix(t)];
 for(int j=0;j<14;j++)P[s++]=Star[a][j]|512;
 for(int j=0;j<14;j++)P[s++]=Star[c][j]|1024;
 assert(s==43);
 memset(vert,0,sizeof vert);memset(edge,0,sizeof edge);
 for(int j=0;j<43;j++) {
  unsigned f=P[j];
  each(v,f){
   unsigned t=f^b(ix(v));occ[t]|=b(j);vert[ix(v)]|=b(j);
   each(x,v&(v-1))edge[edgeid[b(ix(v))|b(ix(x))]]|=b(j);
  }
 }
 for(int j=0;j<43;j++){
  nb[j]=0;int k=0;
  each(v,P[j]){
   unsigned t=P[j]^b(ix(v));assert(pc(occ[t])==2);
   nb[j]|=occ[t];Eorder[j][k++]=ix(occ[t]^b(j));
  }
  nb[j]^=b(j);assert(pc(nb[j])==4);
 }
 for(int j=0;j<43;j++)each(v,P[j])occ[P[j]^b(ix(v))]=0;
 for(int j=0;j<55;j++){cnt[j]=pc(edge[j]);assert(cnt[j]>=3||edges[j]==1536);}
#ifdef TIGHT
 memset(linkOld,0,sizeof linkOld);
 for(int j=0;j<43;j++)each(t,P[j])each(u,P[j]^b(ix(t)))
   linkOld[ix(t)][ix(u)]|=P[j]^b(ix(t))^b(ix(u));
#endif
}
static int make(Added *h,U w){
 /* A possible fourth chart must be a spanning tree of eight tetrahedra. */
 U v=w&-w,left=w;int d=0;
 while(v){
  int i=ix(v);d+=pc(nb[i]&w);
  left^=b(i);v=(v|nb[i])&left;
 }
 if(left||d!=14)return 0;
 int sum3=0,od=0;
 for(int j=0;j<11;j++){
  int x=pc(vert[j]&w);
  if(!x)return 0;
  h->vlength[j]=x+2;sum3+=x==1;od+=x%2;
 }
 U tog=0;
 for(int j=0;j<55;j++){
  int x=pc(edge[j]&w);
  h->gain[j]=x?2-x:0;
  if(x%2)tog|=b(j);
 }
 int l=0;
 each(k,w){
  int i=ix(k);
  for(int j=0;j<4;j++)if(!(w&b(Eorder[i][j])))h->tri[l++]=trip[P[i]][j];
 }
 assert(l==18);
#ifdef TIGHT
 freq[0]++;
 /* In Y+x the only missing pair is 9,10.  At v the disk for
    deleting x uses all the vertices in S and no interior vertices.
    In the other disk, after deletion of v, at most one diagonal
    can fail to be an edge of the old link: the pair 9,10. */
 h->broken=0;
 for(int v=10;v>=0;v--){
  unsigned s=0;each(t,w&vert[v])s|=P[ix(t)];
  s^=b(v);h->around_v[v]=s;
  assert(pc(s)==h->vlength[v]);
  int z=0;each(t,s)z+=pc(linkOld[v][ix(t)]&s);
  int missing=6*pc(s)-12-z;
  if(missing<0||missing>2)return 0;
  if(missing){
   if((s&1536)!=1536)return 0;
   h->broken|=b(v);
  }
 }
 if(pc(h->broken)>3)return 0;
 freq[1]++;
#endif
 h->h=w;h->count3=sum3;h->countodd=od;h->toggle=tog;return 1;
}
static void output(Added *a,Added *c){
 U w=(b(43)-1)^(a->h|c->h);
 int z=0;
 each(k,w)F[z++]=P[ix(k)];
 for(int j=0;j<18;j++){F[z++]=2048|a->tri[j];F[z++]=4096|c->tri[j];}
 assert(z==63);screen(63,10);
}
static void pair(int x,int y){
 setupBase(x,y);stats[0]++;
 int best=63-2*goal;
 W common=((1u<<27)-1)^(A[x]|A[y]);
 en=0;
 for(int z=x;z<(int)nex;z++){
  for(int j=begin[x][z];j<stop[x][z];j++){
   Face *a=&D[j];
   for(int l=begin[y][z];l<stop[y][z];l++){
    Face *c=&D[l];
    stats[1]++;
    if((a->b&c->b)||((a->mask^c->mask)&common))continue;
    stats[2]++;
    U W0=(U)compact(a->mask,common)|((a->a>>21)<<15)|((c->a>>21)<<29);
    if(pc(W0)!=8)continue;
    assert(en<MAXY);
    Added *h=&H[en];
    if(!make(h,W0))continue;
    h->ca=a->a;h->cb=c->a;h->outside=A[z];h->z=z;en++;
   }
  }
 }
 stats[3]+=en;
 U parity=0;
 for(int v=0;v<55;v++)if(cnt[v]%2)parity|=b(v);
 for(int i=1;i<en;i++)for(int j=0;j<i;j++){
  Added *a=&H[i],*c=&H[j];
  if(a->outside&c->outside)continue;
  if((a->h&c->h)|(a->ca&c->ca)|(a->cb&c->cb))continue;
  stats[4]++;
#ifdef TIGHT
  /* At any v that restores nothing in K, the stacked link's
     maximal cliques number 9 (or 8 at 9,10).  Both new vertices
     occur on disjoint subtrees since they are nonadjacent. */
  unsigned exc=a->broken|c->broken;
  int fail=0;
  for(int v=10;v>=0;v--){
   int force=pc(a->around_v[v]&c->around_v[v])>3||
       a->vlength[v]+c->vlength[v]>(v>=9?12:13);
   if(force){if(v>=9){fail=1;break;}exc|=b(v);}
  }
  if(fail||pc(exc)>6)continue;
  freq[2]++;
#endif
  if(a->countodd+c->countodd+pc(parity^a->toggle^c->toggle)>4*best)continue;
  stats[5]++;
  int t=a->count3+c->count3;
  for(int v=0;v<55;v++)t+=cnt[v]+a->gain[v]+c->gain[v]==3;
  if(t>2*best)continue;
  stats[6]++;
  if(distinctEndpoints==2){
#ifdef TIGHT
    int total=0;unsigned broad=0;
    U remain=parity^a->toggle^c->toggle;
    for(int v=0;v<13;v++){
     int t3=0,od=0;
     if(v>=11){Added *which=v==11?a:c;t3=which->count3;od=which->countodd;}
     else{
      t3=(a->vlength[v]==3)+(c->vlength[v]==3);
      U odds=remain&atvertex[v];
      od=pc(odds)+(a->vlength[v]&1)+(c->vlength[v]&1);
      each(z,odds){int k=ix(z);int x=cnt[k]+a->gain[k]+c->gain[k];t3+=x==3;}
      if(od==4&&t3<=2){
       unsigned S=(a->vlength[v]&1)*2048+(c->vlength[v]&1)*4096;
       each(z,odds)S|=edges[ix(z)]^b(v);
       if(!paired(v,S,a,c))od=6; /* cost at least two */
      }
     }
     int k=(t3+1)/2,o=(od+3)/4;if(k<o)k=o;
     if(t3<2){if(v>=9){total=1000;break;}exc|=b(v);}
     if(k==1&&(t3!=2||(v<9&&od!=4))){
      if(v<9)broad|=b(v);else k++;
     }
     total+=k;
    }
    if(pc(exc)>6||total>2*best||total+pc(broad|exc)>2*best+6)continue;
    freq[3]++;
#else
    abort();
#endif
  }
  if(!distinctEndpoints){
    /* Targeted no-Z screen. Missing pair endpoints 9..12 cannot restore.
       Any other label failing the regular test costs a unit or restores.
       2s=4 endpoints, two missing edges each restored at most three times. */
    int nodd[13]={0},th[13]={0};
    nodd[11]=a->countodd;nodd[12]=c->countodd;
    th[11]=a->count3;th[12]=c->count3;
    for(int v=0;v<11;v++){
     nodd[v]=(a->vlength[v]&1)+(c->vlength[v]&1);
     th[v]=(a->vlength[v]==3)+(c->vlength[v]==3);
    }
    for(int v=0;v<55;v++){
     int l=cnt[v]+a->gain[v]+c->gain[v];
     if(l&1)each(u,edges[v]){nodd[ix(u)]++;th[ix(u)]+=l==3;}
    }
    int budget=2*best-13,credits=6;
    for(int v=0;v<13;v++){
     int q=(th[v]+1)/2,oo=(nodd[v]+3)/4;if(oo>q)q=oo;
     if(q>1)budget-=q-1;
     else if(th[v]!=2||(v<9&&nodd[v]!=4)){
      if(v<9&&credits>0)credits--;else budget--;
     }
    }
    if(budget<0)continue;
  }
  stats[7]++;
  output(a,c);
 }
}
static void group(FILE *fp){
 assert(fread(T,sizeof(M),27,fp)==27);
 assert(nex<=500&&nch<=MAXR);
 assert(fread(A,sizeof(W),nex,fp)==nex);
 memset(begin,0,sizeof begin);memset(stop,0,sizeof stop);
 for(unsigned i=0;i<nex;i++){
  int seen[512]={0};int s=0;
  each(z,A[i])each(t,T[ix(z)])seen[T[ix(z)]^b(ix(t))]^=1;
  for(int a=0;a<512;a++)if(seen[a]){assert(s<14);Star[i][s++]=a;}
  assert(s==14);
 }
 for(unsigned i=0;i<nch;i++){
  M labels[2];U r[2];
  assert(fread(labels,sizeof(M),2,fp)==2);assert(fread(r,sizeof(U),2,fp)==2);
  int x=labels[0],y=labels[1];
  assert(x<(int)nex&&y<(int)nex&&pc(r[0])==7&&pc(r[1])==7);
  if(!stop[x][y])begin[x][y]=i;
  stop[x][y]=i+1;
  D[i]=(Face){r[0],r[1],expand(r[0]&((1u<<21)-1),A[x])};
 }
}
int main(int argc,char**argv){
 assert(argc>=6);
 int bucket=atoi(argv[1]),m=atoi(argv[2]),lim=atoi(argv[4]);goal=K=atoi(argv[3]);distinctEndpoints=atoi(argv[5]);use_init();K=goal;
 for(int f=1;f<2048;f++)if(pc(f)==4){
  int k=0;each(t,f)trip[f][k++]=f^b(ix(t));
 }
 int k=0;
 for(int e=1;e<2048;e++)if(pc(e)==2){edges[k]=e;edgeid[e]=k++;}
 assert(k==55);
#ifdef TIGHT
 for(int j=0;j<55;j++)each(t,edges[j])atvertex[ix(t)]|=b(j);
#endif
 FILE *tables=fopen("tmp/tables.in","rb");assert(tables);
 int g=0;
 while(fread(&nex,sizeof nex,1,tables)==1){
  assert(fread(&nch,sizeof nch,1,tables)==1);
  group(tables);g++;
  for(int i=0;i<(int)nex;i++)if(i%m==bucket&&i<lim)for(int j=i+1;j<(int)nex;j++)if(!(A[i]&A[j])){
   id=g*1000000+1000*i+j;pair(i,j);
  }
 }
 assert(g==23);
 for(int j=0;j<8;j++)fprintf(stderr,"%lld ",stats[j]);fputc('\n',stderr);
}
