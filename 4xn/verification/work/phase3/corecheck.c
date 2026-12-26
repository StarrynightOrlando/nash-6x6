/* Three prescribed stars.  Labels 10..12 are pairwise adjacent and
   projected-full. Set first/last to the range of the generated core list. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <assert.h>
#ifdef NDEBUG
#error assertions required
#endif
typedef uint64_t U;typedef __uint128_t V;
#define b(x) ((U)1<<(x))
#define B(x) ((V)1<<(x))
#define each(i,x) for(U i=(x);i;i&=i-1)
#define EACH(i,x) for(V i=(x);i;i&=i-1)
#define ix(x) __builtin_ctzll(x)
#define pc(x) __builtin_popcountll(x)
#define pcV(x) (pc(x)+pc((x)>>64))
#define iv(x) ((U)(x)?ix(x):64+ix((x)>>64))
#define one(x) ((x)&(-(x)))
enum {MAXR=34000,OPTS=2048,BLK=532};
typedef struct {
 V tri,positive,forbid,full,used,plus,own;
 U edges;
 uint16_t ns[10],cells[20],tets[20],labels,avoid,ordC[10][12];
 unsigned char type,d,m[12],nt,root,degree[10],ncell;
 uint8_t orient[20],bip[20];
 int pos[3],alt[3],o[3],wst,nw;
} Choice;
static unsigned shape[16][20],mshape[16];
static unsigned nmin[16],hall[16][OPTS][10];
static unsigned char eidx[8192],tidx[1024];
static uint16_t edges[78],tris[120],oc[40],pairFirst[3][3];
static U commonEdge[3][3],neighbors[3][3];
static V faceEdge[8192],edgeOrd[120];
static int nf,seq[3],tn,serial,lens[3],goal,slo,shi,lo,hi,quiet;
static Choice *allChoices[3];
static int lengths[3];
static long long cnt[40],active[12][30];
static V *pool;
static int pooln;
#ifdef CUTS
#include "cuts.c"
#endif
static inline int sign4(unsigned x,unsigned y,unsigned z,unsigned w){
 return ((x>y)+(x>z)+(x>w)+(y>z)+(y>w)+(z>w))&1;
}
static inline int connected(int j,int k,int r){return (j>k?10:11)==r;}
static inline int orientTwo(int f,unsigned v){return pc(f&(v-1))&1;}
static void prep(Choice *a,int root,int type,int d,unsigned char *map,unsigned old,uint16_t *private){
 /* Rebuild the sphere via its isomorphism to a generated even sphere.
    Compare every private and pair facet with the independently supplied data. */
 int p=0,m=0;unsigned rc=b(root);a->root=root;a->d=d;a->type=type;a->ncell=old;
 V expected=0;
 for(unsigned i=0;i<old;i++){unsigned f=private[i];assert(pc(f)==3&&f<1024);expected|=B(tidx[f]);}
 for(int i=0;i<d;i++){assert(map[i]&&map[i]<=13);a->m[i]=map[i]-1;a->labels|=b(map[i]-1);}
 assert(pc(a->labels)==d&&!(a->labels&rc));
 a->avoid=1023^((a->labels)&1023);
 int inv[8192]={0};
 for(int h=0;h<2*d-4;h++){
  int f=0;each(v,shape[type][h])f|=b(a->m[ix(v)]);
  unsigned t=f|rc;assert(pc(t)==4);inv[t]=h+1;
  if(f<1024){a->tri|=B(tidx[f]);a->cells[m++]=t;}
  a->tets[h]=t;a->used|=faceEdge[t];a->edges|=(U)faceEdge[f]& (b(45)-1);
  each(u,f&1023){
   int v=ix(u);a->ns[v]|=f^b(v);a->degree[v]++;
  }
 }
 assert(expected==a->tri&&m==old);
 a->nt=2*d-4;
 int assigned[20]={0},q[20],head=0,tail=0,parity[20];
 for(int i=0;i<nf;i++)if(oc[i]&rc){assert(inv[oc[i]]);p++;}
 assert(p+m==2*d-4);
 int start=-1;
 for(int k=10;k<13;k++)if(k!=root){
  int i=inv[pairFirst[k-10][root-10]]-1;
  assert(i>=0);if(start<0)start=i;
 }
 assert(start>=0);
 q[tail++]=start;assigned[start]=1;parity[start]=a->orient[start]=0;
 while(head<tail){
  int i=q[head++];int t=a->tets[i];
  for(int j=0;j<a->nt;j++)if(i!=j){
   unsigned w=t&a->tets[j];if(pc(w)!=3)continue;
   int sig=a->orient[i]^1^orientTwo(t,w^t)^orientTwo(a->tets[j],w^a->tets[j]);
   if(!assigned[j]){assigned[j]=1;q[tail++]=j;parity[j]=parity[i]^1;a->orient[j]=sig;}
   else assert(a->orient[j]==sig&&parity[j]==(parity[i]^1));
  }
 }
 assert(tail==a->nt);
 for(int k=10;k<13;k++)if(k!=root){
  int i=inv[pairFirst[k-10][root-10]]-1;
  a->pos[k-10]=a->orient[i];a->alt[k-10]=parity[i];
  for(int j=0;j<a->nt;j++)if(a->tets[j]&b(k))assert(neighbors[root-10][k-10]&(a->tets[j]^rc^b(k)));
 }
 int nxt[10][13]={0};
 for(int j=0;j<a->nt;j++){
  unsigned f=a->tets[j]^rc;
  a->bip[j]=parity[j];
  if(f<1024&&!(a->orient[j]^orientTwo(a->tets[j],rc)))a->positive|=B(tidx[f]);
  if(f<1024&&parity[j])a->plus|=B(tidx[f]);
  each(x,f&1023){
   int v=ix(x);unsigned y=f^b(v),u=ix(y),w=ix(y&(y-1));
   if(a->orient[j]^sign4(root,v,u,w)){int h=w;w=u;u=h;}
   nxt[v][u]=w;
  }
 }
 for(int v=0;v<10;v++)if(a->degree[v]){
  int h=ix(a->ns[v]),j=h;
  for(int t=0;t<a->degree[v];t++){
   a->ordC[v][t]=j;j=nxt[v][j];
  }
  assert(j==h);
 }
 for(int j=0;j<120;j++)if(!(edgeOrd[j]&~a->edges))a->full|=B(j);
 a->forbid=a->full^a->tri;assert(!(a->tri&~a->full));
 /* Lift all minimal necessary restoration sets on this sphere. */
 int mm=0;a->wst=pooln;
 for(int j=0;j<nmin[type];j++){
  unsigned *h=hall[type][j],k=*h;
  if(k+12-d>(unsigned)shi)continue;
  V z=0;
  for(unsigned i=1;i<=k;i++){
   unsigned x=h[i];
   z|=B(eidx[b(a->m[ix(x)])|b(a->m[ix(x&(x-1))])]);
  }
  assert(!(z&a->used)&&pcV(z)==k);
  pool[pooln++]=z;mm++;
 }
 a->nw=mm;
}
static inline int compat(const Choice *a,const Choice *c){
 int i=a->root,j=c->root;
#ifdef OCTA_SEPARATE
 if(a->d==6||c->d==6)return 0;
#endif
 if(24-a->d-c->d>shi||!a->nw||!c->nw)return 0;
 if((a->forbid&c->tri)|(c->forbid&a->tri))return 0;
 if(a->edges&c->edges&commonEdge[i-10][j-10])return 0;
 int rev=a->pos[j-10]^c->pos[i-10];
 V w=a->tri&c->tri;
 if(w){
  V dif=a->positive^c->positive;
  if(rev?(w&dif):(w&~dif))return 0;
 }
 /* Prescribed cyclic orders of internally disjoint paths between i,j
    in the oriented vertex figure at v have opposite restrictions. */
 for(int v=0;v<10;v++){
  U common=a->ns[v]&c->ns[v];
  int direct=!!(a->ns[v]&b(j));
  if(pc(common)+direct<=2)continue;
  int p[13];int t=0;
  for(int h=0;h<a->degree[v];h++){
   int u=a->ordC[v][h];
   if(u==j)p[i]=t++;
   else if(common&b(u))p[u]=t++;
  }
  assert(t==pc(common)+direct);
  int prev=-1;
  for(int h=0;h<c->degree[v];h++){
   int u=c->ordC[v][h];
   if(u!=i&&!(common&b(u)))continue;
   int l=p[u];
   if(prev!=-1&&l!=(rev?(prev+1==t?0:prev+1):(prev==0?t-1:prev-1)))return 0;
   prev=l;
  }
 }
 return 1;
}
static inline int req(Choice *a,V used,int oldlim){
 for(int i=0;i<a->nw;i++){
  V e=pool[a->wst+i];
  if(!(e&used)&&pc((U)e&(b(45)-1))<=oldlim)return 1;
 }
 return 0;
}
static inline V clashes(Choice *a,Choice *c){
 V diff=a->plus^c->plus;int rev=a->alt[c->root-10]^c->alt[a->root-10];
 return (a->tri&c->tri)&(rev?diff:~diff);
}
static void deep(Choice *,Choice *,Choice *,int,int);
static inline void combine(Choice *a,Choice *c,Choice *d){
 cnt[0]++;
 int miss=36-a->d-c->d-d->d;
 if(miss>shi)return;
 int i=a->root-10,j=c->root-10,k=d->root-10;
 if((a->pos[j]^c->pos[i]^c->pos[k]^d->pos[j]^d->pos[i]^a->pos[k])||
    (a->alt[j]^c->alt[i]^c->alt[k]^d->alt[j]^d->alt[i]^a->alt[k]))return;
 if(a->tri&c->tri&d->tri)return;
 cnt[1]++;
 U usedE=a->edges|c->edges|d->edges;
 int avail=45-pc(usedE);
 if(avail+miss<slo)return;
 V bnd=a->tri^c->tri^d->tri;
 int n=65-nf-a->ncell-c->ncell-d->ncell;
 int f=pcV(bnd);
 /* There are n-s old tetrahedra, (4(n-s)-f)/2 internal triangles.
    Each previously unused edge retained on the ten old vertices needs
    at least three incidences at internal triangles. Each internal
    triangle can serve at most three such edges. */
 int h=shi<avail+miss?shi:avail+miss;
 int l=slo<miss?miss:slo;
 if(l>h)return;
 if(f>4*(n-l)||n-l<0||2*(n-l)-f/2<avail+miss-l)return;
 cnt[2]++;
 /* The crossing graph on three star centers and their common neighbors
    lies on the vertex figure sphere; in particular it contains no K3,3. */
 for(int v=0;v<10;v++)if(pc(a->ns[v]&c->ns[v]&d->ns[v])>=3)return;
 cnt[3]++;
 V used=a->used|c->used|d->used;
 if(!req(a,used,h-miss)||!req(c,used,h-miss)||!req(d,used,h-miss))return;
 cnt[4]++;
 deep(a,c,d,l,h);
}
static U *tab1,*tab2;
static int part,parts=1;
static void checkCase(void){
 /* Tables of compatible pairs. Sparse on many cores. */
 int A=lengths[0],B0=lengths[1],D=lengths[2];
 int width=(D+63)/64;assert(width<=BLK);
 U *tab[2]={tab1,tab2};memset(tab1,0,A*width*sizeof(U));memset(tab2,0,B0*width*sizeof(U));
 for(int r=0;r<2;r++)for(int x=0;x<lengths[r];x++){
  if(serial==909&&r==1&&x%parts!=part)continue;
  U *line=tab[r]+x*width;Choice *v=allChoices[r]+x;
  for(int z=0;z<D;z++)if(compat(v,allChoices[2]+z))line[z>>6]|=b(z&63);
 }
 for(int x=0;x<A;x++)for(int y=0;y<B0;y++){
  if(serial==909&&y%parts!=part)continue;
  Choice *u=allChoices[0]+x,*v=allChoices[1]+y;
  if(!compat(u,v))continue;
  for(int h=0;h<width;h++)each(z,tab1[x*width+h]&tab2[y*width+h])combine(u,v,allChoices[2]+(h*64+ix(z)));
 }
}
static void init(void){
#ifdef CUTS
 cutinit();
#endif
 int n=0;
 for(unsigned x=0;x<8192;x++)if(pc(x)==2){edges[n]=x;eidx[x]=n++;}
 assert(n==78);
 for(unsigned x=0;x<8192;x++)if(pc(x)<=4){
  each(i,x)each(j,i&(i-1))faceEdge[x]|=B(eidx[b(ix(i))|b(ix(j))]);
 }
 n=0;for(int x=0;x<1024;x++)if(pc(x)==3){tris[n]=x;tidx[x]=n;edgeOrd[n++]=faceEdge[x];}
 assert(n==120);
 FILE *f=fopen("tmp/spheres.out","r");assert(f);
 for(int i=1;i<=15;i++){
  int n;assert(fscanf(f,"%d",&n)==1);mshape[i]=n;
  for(int j=0;j<2*n-4;j++)assert(fscanf(f,"%u",&shape[i][j])==1);
 }
 fclose(f);f=fopen(shi<=7?"tmp/minimal.txt":"tmp/minimal9.txt","r");assert(f);
 for(int i=1;i<=15;i++){
  int a;assert(fscanf(f,"%d %u",&a,&nmin[i])==2&&a==i&&nmin[i]<OPTS);
  for(unsigned h=0;h<nmin[i];h++){
   unsigned *e=hall[i][h];assert(fscanf(f,"%u",e)==1&&*e<=9);
   for(unsigned j=1;j<=*e;j++)assert(fscanf(f,"%u",e+j)==1);
  }
 }
 fclose(f);
 for(int i=0;i<3;i++){allChoices[i]=malloc(MAXR*sizeof(Choice));assert(allChoices[i]);}
}
#ifndef DRIVER
static void deep(Choice *a,Choice *b0,Choice *c,int l,int h){}
#endif
static void readCases(int begin,int end,int cap,int bucket,int modulus){
 FILE *f=fopen("tmp/cores.bin","rb");assert(f);
 uint32_t rec[6];int rows=0;
 while(fread(rec,sizeof(int),6,f)==6){
  serial=rec[0];tn=rec[1];nf=rec[2];for(int i=0;i<3;i++)seq[i]=rec[3+i]+10;
  assert(serial==rows++&&nf<40);
  assert(fread(oc,2,nf,f)==nf);
  int hit=serial>=begin&&serial<=end&&serial%modulus==bucket;
  if(hit){
   memset(neighbors,0,sizeof neighbors);memset(pairFirst,0,sizeof pairFirst);
   for(int a=0;a<3;a++)for(int c=a+1;c<3;c++){
    int p=b(10+a)|b(10+c);unsigned mask=0;U e=0;
    for(int j=0;j<nf;j++)if((oc[j]&p)==p){
     if(!pairFirst[a][c])pairFirst[a][c]=pairFirst[c][a]=oc[j];
     unsigned old=oc[j]&1023;mask|=old;if(pc(old)==2)e|=b(eidx[old]);
     neighbors[a][c]|=oc[j]^p;
    }
    neighbors[c][a]=neighbors[a][c];U forbid=0;
    for(int z=0;z<45;z++)if((edges[z]&mask)==edges[z])forbid|=b(z);
    commonEdge[a][c]=commonEdge[c][a]=forbid&~e;
   }
   pooln=0;
  }
  for(int j=0;j<3;j++){
   int n;assert(fread(&n,4,1,f)==1&&n<=MAXR);lengths[j]=n;
   if(hit){
    int wc=0;
    /* allocate up to the exact number of possible lists at this core,
       growing the shared array when the larger examples occur */
    (void)wc;
   }
   for(int s=0;s<n;s++){
    uint8_t p[15];uint16_t w[20];assert(fread(p,1,15,f)==15&&p[14]<=20);
    assert(fread(w,2,p[14],f)==p[14]);
    if(hit&&!((j==0||j==1)&&cap>0&&s>=cap)){
     Choice *x=allChoices[j]+s;memset(x,0,sizeof(Choice));
     static size_t avail=0;
     if(pooln+OPTS>avail){avail=(pooln+OPTS)*2;pool=realloc(pool,avail*sizeof(V));assert(pool);}
     prep(x,seq[j],p[0],p[1],p+2,p[14],w);
#ifdef CUTS
     cutprep(j,s,x);
#endif
    }
   }
   if(j<2&&cap>0&&lengths[j]>cap)lengths[j]=cap;
  }
  if(hit){
   int width=(lengths[2]+63)/64;
   tab1=realloc(tab1,((size_t)lengths[0]*width+1)*sizeof(U));tab2=realloc(tab2,((size_t)lengths[1]*width+1)*sizeof(U));assert(tab1&&tab2);
   long long start0=cnt[0],start1=cnt[4];checkCase();
 if(!quiet)fprintf(stderr,"row %d %d %d %d %lld %lld\n",serial,lengths[0],lengths[1],lengths[2],cnt[0]-start0,cnt[4]-start1);
  }
 }
 assert(rows==917&&feof(f));fclose(f);
}
#ifndef DRIVER
int main(int argc,char **argv){
 assert(argc>=6);
 slo=atoi(argv[1]);shi=atoi(argv[2]);quiet=argc>6?atoi(argv[6]):0;
 init();readCases(atoi(argv[3]),atoi(argv[4]),atoi(argv[5]),0,1);
 for(int j=0;j<5;j++)fprintf(stderr,"%lld ",cnt[j]);fputc('\n',stderr);
 return 0;
}
#endif
