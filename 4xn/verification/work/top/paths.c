/* Lift the neighbourly 12-label list by a saturated path. A transition removes
   one slot from the current tetrahedron and introduces one previously unused label.
   A label leaving the patch is final from then on. All comparisons are integral. */
#include <stdio.h>
#include <stdint.h>
#include <string.h>
#include <stdlib.h>
#include <assert.h>
#ifdef NDEBUG
#error assertions required
#endif
#define BIT(j) (1u<<(j))
#define each(i,x) for(unsigned i=(x);i;i&=i-1)
#define ix(x) __builtin_ctz(x)
#define weight(x) __builtin_popcount(x)
static unsigned cell[54],other[4096],old[54][4],nodes[4096][4];
static int id,slot[4],tag[4],route[9],W[13][13];
static long long hit[15],input;
static int dpen[13][13];
static inline void ch(int a,int b,int x){W[a][b]+=x;W[b][a]+=x;}
/* A vertex with d degree-three incident edges needs d omissions.
   At most two such edges at different vertices can be opposite in any tetrahedron.
   Each omitted facet contributes at most two odd-link endpoints at a vertex. */
static inline int penalty(unsigned v){
 int n3=0,odd=0;
 for(unsigned b=0;b<13;b++){
  int x=W[v][b];
  n3+=x==3;odd+=x&1;
 }
 return dpen[n3][odd];
}
static void emit(void){
 unsigned f[65];int n=0;
 uint64_t A=0;
 for(int k=0;k<9;k++)A|=UINT64_C(1)<<route[k];
 assert(__builtin_popcountll(A)==9);
 for(int j=0;j<54;j++)if(!(A>>j&1))f[n++]=cell[j];
 for(int k=0;k<9;k++)for(int l=0;l<4;l++){
  int j=route[k],v=old[j][l];
  if(!(A>>v&1))f[n++]=(cell[j]&cell[v])|4096;
 }
 assert(n==65);
 int chk[13][13]={0};
 for(int h=0;h<65;h++)each(a,f[h])each(b,a&(a-1)){
  int x=ix(a),y=ix(b);
  chk[x][y]++;chk[y][x]++;
 }
 assert(memcmp(chk,W,sizeof W)==0);
 printf("%d",id);for(int j=0;j<65;j++)printf(" %u",f[j]);puts("");
}
static inline void step(int t,int x,int y,int z,int v,int s){
 ch(x,y,-s);ch(y,z,-s);ch(z,x,-s);
 ch(x,v,s);ch(y,v,s);ch(z,v,s);
 ch(x,12,s);ch(y,12,s);ch(z,12,s);
 ch(v,12,3*s);
}
static void traverse(int k,unsigned labels,int budget){
 hit[k]++;
 if(k==8){
  if(route[0]>route[8])return;
  for(int j=0;j<4;j++)budget-=penalty(slot[j]);
  if(budget>=0){hit[9]++;emit();}
  return;
 }
 for(int j=0;j<4;j++){
  if(tag[j] && (tag[j]-1)%2!=k%2)continue;
  if(tag[j]){int duration=k-tag[j]+1;if(duration%2)abort();}
  int w=slot[j];
  unsigned face=cell[route[k]]^BIT(w);
  int b=other[face]^route[k];
  unsigned incoming=cell[b]^face;
  if(labels&incoming)continue;
  int p=penalty(w);
  if(p>budget)continue;
  /* Retired slot labels never appear in a later tetrahedron. */
  int x=slot[(j+1)%4],y=slot[(j+2)%4],z=slot[(j+3)%4],v=ix(incoming);
  int prev=tag[j];tag[j]=k+1;slot[j]=v;route[k+1]=b;
  step(k,x,y,z,v,1);
  traverse(k+1,labels|incoming,budget-p);
  step(k,x,y,z,v,-1);
  slot[j]=w;tag[j]=prev;
 }
}
static void run(void){
 memset(W,0,sizeof W);
 for(int j=0;j<54;j++){
  unsigned f=cell[j];assert(weight(f)==4 && f<4096);
  for(int i=0;i<4;i++){
   int v=nodes[f][i];
   other[f^BIT(v)]^=j;
   for(int l=0;l<4;l++)if(l!=i)W[v][nodes[f][l]]++;
  }
 }
 for(int j=0;j<54;j++){
  unsigned f=cell[j];
  for(int i=0;i<4;i++){
   int v=nodes[f][i];
   int h=other[f^BIT(v)]^j;
   assert(h>=0 && h<54 && (cell[h]&f)==(f^BIT(v)));
   old[j][i]=h;
  }
 }
 for(int v=0;v<12;v++)for(int y=0;y<v;y++)assert(W[v][y]>=3);
 for(int j=0;j<54;j++){
  for(int a=0;a<4;a++){
   slot[a]=nodes[cell[j]][a];
   ch(slot[a],12,3);
   for(int b=0;b<a;b++)ch(slot[a],slot[b],1);
  }
  route[0]=j;
  traverse(0,cell[j],2);
  for(int a=0;a<4;a++){
   ch(slot[a],12,-3);
   for(int b=0;b<a;b++)ch(slot[a],slot[b],-1);
  }
 }
 for(int j=0;j<54;j++)for(int l=0;l<4;l++)other[cell[j]^BIT(nodes[cell[j]][l])]=0;
}
int main(int argc,char**argv){
 for(int i=0;i<=12;i++)for(int j=0;j<=12;j++){
  int p=i<2?99:i-2;
  if(p<(j+1)/2-2)p=(j+1)/2-2;
  dpen[i][j]=p;
 }
 for(int i=0;i<4096;i++)if(weight(i)==4){
  int j=0;each(s,i)nodes[i][j++]=ix(s);
 }
 int bucket=atoi(argv[1]),n=atoi(argv[2]);
 char line[2048];
 while(fgets(line,sizeof line,stdin)){
  char *p=line;id=(int)strtol(p,&p,10); if(id%n!=bucket)continue;
  for(int j=0;j<54;j++)cell[j]=(unsigned)strtol(p,&p,10);
  input++;run();
 }
 fprintf(stderr,"%lld",input);for(int i=0;i<=9;i++)fprintf(stderr," %lld",hit[i]);fputc('\n',stderr);
}
