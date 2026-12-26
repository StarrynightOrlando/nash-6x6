/* Start on eleven labelled vertices. Add a vertex 11 of degree ten,
   with no lost old edges, then subdivide a length-eight edge with vertex 12. */
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <assert.h>
#include <string.h>
#ifdef NDEBUG
#error assertions required
#endif
typedef uint64_t U;
#define each(i,x) for(U i=(x);i;i&=i-1)
#define ix(x) __builtin_ctzll(x)
#define pc(x) __builtin_popcountll(x)
#define b(x) ((U)1<<(x))
static unsigned cell[44],op[2048],verts[2048][4],edges[66],pos[4096];
static U adj[44],ALL;
static int row;
static long long cnt[6];
static int length[4096];
static U three[2],eight[2];static int t3;
static inline void add(int e,int s){
 int x=length[e],k=pos[e];length[e]+=s;
 int a=(x+s==3)-(x==3),c=(x+s==8)-(x==8);
 if(a){three[k>>6]^=b(k&63);t3+=a;}
 if(c)eight[k>>6]^=b(k&63);
}
static void check(U A){
 cnt[0]++;
 if(t3>14||!(eight[0]|eight[1]))return;
 cnt[1]++;
 unsigned B[53];int q=0;
 each(z,ALL^A)B[q++]=cell[ix(z)];
 each(z,A){
  int i=ix(z);
  each(y,adj[i]&~A)B[q++]=2048|(cell[i]&cell[ix(y)]);
 }
 assert(q==53);
 for(int k=0;k<2;k++)each(v,eight[k]){
  int e=edges[64*k+ix(v)],l=0;
  unsigned newF[61];int x=0;
  for(int j=0;j<53;j++){
   if((B[j]&e)==e){l+=(length[B[j]^e]==3);}
   else newF[x++]=B[j];
  }
  assert(x==45);
  if(t3-l>6)continue;
  for(int j=0;j<53;j++)if((B[j]&e)==e){
   each(a,e)newF[x++]=(B[j]^b(ix(a)))|4096;
  }
  assert(x==61);
  cnt[2]++;
  printf("%d",row);
  for(int j=0;j<61;j++)printf(" %u",newF[j]);
  putchar('\n');
 }
}
static void update(unsigned w,int direction){
 each(j,w){
  add(2048|b(ix(j)),3*direction);
  each(k,j&(j-1))add(b(ix(j))|b(ix(k)),direction);
 }
}
static inline void move(unsigned x,unsigned y,unsigned z,unsigned w,int direction){
 add(x|y,-direction);add(x|z,-direction);add(y|z,-direction);
 add(x|w,direction);add(y|w,direction);add(z|w,direction);
 add(x|2048,direction);add(y|2048,direction);add(z|2048,direction);
 add(w|2048,3*direction);
}
static void grow(U A,U frontier,U blocked,int used,int depth){
 if(depth==7){check(A);return;}
 while(frontier){
  int j=ix(frontier);frontier^=b(j);blocked|=b(j);
  unsigned w=cell[j]&~used;
  if(!w)continue;
  assert(pc(w)==1);
  unsigned tri=cell[j]^w,x=tri&-tri,yz=tri^x,y=yz&-yz,z=yz^y;
  move(x,y,z,w,1);
  grow(A|b(j),frontier|(adj[j]&~blocked),blocked,used|w,depth+1);
  move(x,y,z,w,-1);
 }
}
static void run(void){
 memset(length,0,sizeof length);memset(three,0,sizeof three);memset(eight,0,sizeof eight);t3=0;
 for(int i=0;i<44;i++){
  unsigned f=cell[i];assert(pc(f)==4&&f<2048);
  each(j,f){
   op[f^b(ix(j))]^=i;
   each(k,j&(j-1))add(b(ix(j))|b(ix(k)),1);
  }
 }
 for(int i=0;i<44;i++){
  unsigned f=cell[i];adj[i]=0;
  each(j,f){
   int g=op[f^b(ix(j))]^i;
   assert(g<44&&(cell[g]&f)==(f^b(ix(j))));
   adj[i]|=b(g);
  }
 }
 for(int i=0;i<44;i++)each(j,cell[i])op[cell[i]^b(ix(j))]=0;
 for(int i=0;i<44;i++){
  update(cell[i],1);U stop=b(i+1)-1;
  grow(b(i),adj[i]&~stop,stop,cell[i],1);
  update(cell[i],-1);
 }
}
int main(int argc,char**argv){
 int bucket=atoi(argv[1]),n=atoi(argv[2]);
 ALL=b(44)-1;
 int k=0;for(int e=0;e<4096;e++)if(pc(e)==2){pos[e]=k;edges[k++]=e;}
 char ln[1024];
 while(fgets(ln,sizeof ln,stdin)){
  char *p=ln;row=(int)strtol(p,&p,10);if(row%n!=bucket)continue;
  for(int i=0;i<44;i++)cell[i]=(unsigned)strtol(p,&p,10);
  cnt[3]++;run();
 }
 fprintf(stderr,"%lld %lld %lld %lld\n",cnt[3],cnt[0],cnt[1],cnt[2]);
}
