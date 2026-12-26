/* Insert vertex 12 over a labelled, simplicial, twelve-point base.
   A tree or a unicycle with specified missing degree.
   The parity toggle of attaching a tetrahedron is its six edges
   plus the four new spokes.  The identity holds for any patch since
   deleting an interior edge and inserting on a boundary edge change
   degree by -t and 2-t respectively, where t is the patch multiplicity.
   At the new vertex the degree of a spoke is h+2-2a (h incident patch
   tetrahedra, a incident interior edges).  This is Euler for a disk. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <assert.h>
#include <string.h>
#ifdef TWOH
#include "linkcheck.h"
#endif
#ifdef THREEH
#include "link3.h"
#endif
#ifdef HIGHER
#include "universal.h"
#endif
#ifdef NDEBUG
#error assertions required
#endif
typedef uint64_t U;typedef __uint128_t V;
#define b(x) ((U)1<<(x))
#define B(x) ((V)1<<(x))
#define each(i,x) for(U i=(x);i;i&=i-1)
#define ix(x) __builtin_ctzll(x)
#define pc(x) __builtin_popcountll(x)
#define pcV(x) (pc(x)+pc((x)>>64))
#define LO 0x1111111111111ULL
extern int K,id,F[72];extern void use_init(void);extern void screen(int,int);
static int n,d,r,s,cap,extra,cycles,target,selectMode,skipSym,allpairs;
static U all,adj[54],cellEdge[66],cellV[12],pack[10][256];
static V flips[4096],old3,oldpar,chg[54],spoke[4096],inc[13];
static unsigned indexEdge[8192],pair[78],op[4096],tet[54],entry[4096][6],missing;
static long long counts[14];
static inline U vector(V set){
 U a=(U)set,t=(U)(set>>64);
 return pack[0][a&255]+pack[1][a>>8&255]+pack[2][a>>16&255]+pack[3][a>>24&255]
       +pack[4][a>>32&255]+pack[5][a>>40&255]+pack[6][a>>48&255]+pack[7][a>>56]
       +pack[8][t&255]+pack[9][t>>8];
}
static inline U cost1(U deg,U dl){
 /* Evaluate sum_v (max(1,ceil(deg/4),ceil(dl/2)) - 1) by thresholds.
    Number of degree-three neighbors is at most 2d/3 <=8 (each triangle
    in the spherical vertex link contains at most one). */
 U a=(deg+2*LO)&(8*LO),c=((deg>>1)&(7*LO));
 U o2=((c+3*LO)&(8*LO));
 U v=(dl+5*LO)&(8*LO),w=(dl+3*LO)&(8*LO),h=(dl+LO)&(8*LO);
 return pc(a|v)+pc(o2|w)+pc(h);
}
static inline void emit(U mask,V odd,V th){
 int j=0;
 each(z,all^mask)F[j++]=tet[ix(z)];
 each(z,mask){
  int i=ix(z);
  each(u,adj[i]&~mask)F[j++]=4096|(tet[i]&tet[ix(u)]);
 }
 assert(j==65-s);
#ifdef DEEP
 int q[78]={0};
 for(int i=0;i<j;i++)each(a,F[i])each(c,a&(a-1))q[indexEdge[b(ix(a))|b(ix(c))]]++;
 for(int i=0;i<78;i++){assert(((odd>>i)&1)==(q[i]&1));assert(((th>>i)&1)==(q[i]==3));}
#endif
#ifdef TWOH
 if(!checkLinks2(F,j,2*K))return;
#endif
#ifdef THREEH
 if(!tryLinks3(F,j,2*K,12,cycles))return;
#endif
#ifdef HIGHER
 if(!check13(F,j,2*K,12,cycles,0,6,0))return;
#endif
 screen(j,10);
}
static inline void test(U mask,V odd,U rest){
 counts[3]++;
 if(pcV(odd)>4*cap)return;
 counts[4]++;
 U deg=vector(odd);
 if(!selectMode){
  U high=(deg+2*LO)&(8*LO);
  if(pc(high)>extra)return;
 }
 counts[5]++;
 /* Exactly the old three-edges that have even patch multiplicity
    remain three-edges. The other old three-edges are precisely the
    covered old edges of higher valence with one old facet left. */
 V th=old3&odd;U dl=vector(th);
 if(pcV(th)>2*cap||(!selectMode&&(int)cost1(deg,dl)>extra))return;
 counts[6]++;
 unsigned spokes=0;
 for(int k=0;k<12;k++){
  int x=pc(cellV[k]&mask);
  if(x-2*!!(rest&b(k))-2*!!(rest&b(k+12))-2*!!(rest&b(k+24))==1)spokes|=b(k);
 }
 th|=spoke[spokes];
 if(pcV(th)>2*cap||(!selectMode&&(int)cost1(deg,vector(th))>extra))return;
 counts[7]++;
 V testMore=odd&~old3&(B(66)-1);
 for(int q=0;q<2;q++){
  each(x,(U)(testMore>>(q*64))){
   int j=ix(x)+q*64;
   if(pc(cellEdge[j]&~mask)==1)th|=B(j);
  }
 }
 if(pcV(th)>2*cap||(!selectMode&&(int)cost1(deg,vector(th))>extra))return;
 counts[8]++;
#ifdef CUSTOM
 extern void local(U,V,V,U,U);
 local(mask,odd,th,deg,vector(th));
#else
 emit(mask,odd,th);
#endif
}
static void grow(U mask,U front,U blocked,unsigned labels,int t,V parity,int e){
 while(front){
  int i=ix(front);front^=b(i);blocked|=b(i);
  unsigned v=tet[i]&~labels;
  if(!v)continue;
  if(t==target-1){
   if(skipSym==2&&((labels|v)&missing)!=missing)continue;
   test(mask|b(i),parity^chg[i],e);
  }else grow(mask|b(i),front|(adj[i]&~blocked),blocked,labels|v,t+1,parity^chg[i],e);
 }
}
/* Two interior edges. Their complete cyclic stars meet in one tetrahedron,
   in two adjacent tetrahedra, or are joined by a unique simple path.
   The remaining tree components may be grown by fresh labels. */
static void attach(U mask,unsigned labels,V parity,int first,int second,int fresh){
 unsigned common=pair[first]&pair[second];
 if(first>=second||(common&&!allpairs))return;
 U w=cellEdge[second];
 if(pc(mask&w)!=(common&&!fresh?2:1))return;
 U patch=mask|w;int cells=pc(patch);
 if(cells>target)return;
 each(v,w&~mask){int k=ix(v);labels|=tet[k];parity^=chg[k];}
 if(pc(labels)!=cells+1)return;
 counts[9]++;
 int e=pair[first]|pair[second]|(common<<12);
 if(cells==target){test(patch,parity,e);return;}
 U front=0;each(v,patch)front|=adj[ix(v)];
 grow(patch,front&~patch,patch,labels,cells,parity,e);
}
static void bridge(U mask,unsigned labels,V parity,int first,U front,int len){
 if(len+3>target)return;
 each(v,front){
  int j=ix(v);unsigned f=tet[j];
  if(!(f&~labels)||pc(adj[j]&mask)!=1)continue;
  U z=mask|b(j);unsigned l=labels|f;V p=parity^chg[j];
  for(int q=0;q<6;q++){
   int k=entry[f][q];
   if(pair[k]&(f&~labels))attach(z,l,p,first,k,1);
  }
  bridge(z,l,p,first,adj[j]&~z,len+1);
 }
}
void start(int source,int goal,int mode){
 use_init();r=source;n=54-r;K=goal;
 cycles=mode%10;s=(mode/10)%10;selectMode=(mode/100)%10;skipSym=mode/1000;
 allpairs=cycles==4;if(allpairs)cycles=2;
 d=12-(s-r-cycles);target=d-3+cycles;
 assert(cycles>=0&&cycles<=2);
 assert(s>=r+cycles&&s<=10&&d>=6);
 all=b(n)-1;cap=65-2*K-s;extra=2*cap-13;
 int p=0;
 for(unsigned e=0;e<8192;e++)if(pc(e)==2){
  pair[p]=e;indexEdge[e]=p;U cost=0;
  each(a,e){cost|=b(4*ix(a));inc[ix(a)]|=B(p);}
  for(int j=0;j<256;j++)if(j&b(p%8))pack[p/8][j]+=cost;
  p++;
 }
 assert(p==78);
 for(unsigned f=1;f<4096;f++){
  int j=0;
  each(a,f)spoke[f]|=B(indexEdge[4096|b(ix(a))]);
  if(pc(f)==4){
   flips[f]=spoke[f];
   each(a,f)each(c,a&(a-1)){
    int k=indexEdge[b(ix(a))|b(ix(c))];
    entry[f][j++]=k;flips[f]|=B(k);
   }
  }
 }
}
static void setBase(int row,const unsigned *arr){
 id=row;counts[0]++;
 memcpy(tet,arr,n*sizeof(unsigned));memset(cellEdge,0,sizeof cellEdge);memset(cellV,0,sizeof cellV);
 for(int i=0;i<n;i++){
  unsigned f=tet[i];chg[i]=flips[f];
  each(v,f){op[f^b(ix(v))]^=i;cellV[ix(v)]|=b(i);}
  for(int j=0;j<6;j++)cellEdge[entry[f][j]]|=b(i);
 }
 int ll=0;old3=0;oldpar=0;missing=0;
 for(int i=0;i<66;i++){
  int x=pc(cellEdge[i]);if(!x){missing|=pair[i];ll++;}
  else if(x==3)old3|=B(i);
  if(x&1)oldpar|=B(i);
 }
 assert(ll==r);
 for(int i=0;i<n;i++){
  adj[i]=0;unsigned f=tet[i];
  each(v,f){
   unsigned t=f^b(ix(v));int j=op[t]^i;
   assert(j>=0&&j<n&&j!=i);
   adj[i]|=b(j);if(j<i)op[t]=0;
  }
 }
}
void collect(int row,const unsigned *arr){
 setBase(row,arr);
 /* Both orientations of the unique absent pair are available when
    r=1, as the base generator deletes an arbitrary endpoint. */
 if(skipSym&&r==1){
  int a=ix(missing),c=ix(missing^b(a));assert(c==11);
  U g=0,h=0;
  for(int j=0;j<12;j++)if(j!=c&&j!=a){
   g+=b(4*pc(cellEdge[indexEdge[b(a)|b(j)]]));
   h+=b(4*pc(cellEdge[indexEdge[b(c)|b(j)]]));
  }
  if(g>h)return;
 }
 counts[1]++;
 if(cycles==0){
  for(int i=0;i<n;i++){
   U w=b(i+1)-1;
   grow(b(i),adj[i]&~w,w,tet[i],1,oldpar^chg[i],0);
  }
 }else{
  for(int i=0;i<66;i++){
   U w=cellEdge[i];int h=pc(w);
   if(!w||h>target)continue;
   unsigned f=0;V parity=oldpar;U front=0;
   each(v,w){int k=ix(v);front|=adj[k];f|=tet[k];parity^=chg[k];}
   assert(pc(f)==h+2);counts[2]++;
   if(cycles==2){
    each(v,w){
     unsigned t=tet[ix(v)];attach(w,f,parity,i,indexEdge[t^pair[i]],0);
     if(allpairs)each(a,pair[i])each(c,t^pair[i]){
      int j=indexEdge[b(ix(a))|b(ix(c))];
      if(!(cellEdge[j]&w&(b(ix(v))-1)))attach(w,f,parity,i,j,0);
     }
    }
    bridge(w,f,parity,i,front&~w,h);
   }else if(h==target)test(w,parity,pair[i]);
   else grow(w,front&~w,w,f,h,parity,pair[i]);
  }
 }
}
void summary(void){for(int i=0;i<9;i++)fprintf(stderr,"%lld ",counts[i]);}
#ifdef MAIN
int main(int argc,char **argv){
 assert(argc>=5);
 int bucket=atoi(argv[1]),m=atoi(argv[2]),lim=argc>=6?atoi(argv[5]):1000000000;
 start(0,atoi(argv[3]),atoi(argv[4]));
 char ln[1024];
 while(fgets(ln,sizeof ln,stdin)){
  char *p=ln;id=(int)strtol(p,&p,10);if(id%m!=bucket)continue;
  unsigned masks[54];
  for(int j=0;j<54;j++)masks[j]=(unsigned)strtol(p,&p,10);
  assert(!strtol(p,&p,10));collect(id,masks);
  if(counts[0]>=lim)break;
 }
 summary();
#ifdef TWOH
 for(int j=0;j<4;j++)fprintf(stderr,"%lld ",charged[j]);
#endif
 fputc('\n',stderr);return 0;
}
#endif
