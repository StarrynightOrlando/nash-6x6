/* Missing one edge: delete an endpoint. Grow arbitrary stacked visible trees on
   eleven labels in a 12-point complete base. Filter by projected deficits. */
#define main original_main
#include "../../tmp/s13.c"
#undef main
#include <assert.h>
#ifdef NDEBUG
#error assertions required
#endif
typedef uint64_t Word;
#define bits(w) __builtin_popcountll(w)
#define indexbit(w) __builtin_ctzll(w)
#define loop(v,f) for(Word v=(f);v;v&=v-1)
#define bit(k) (1ULL<<(k))
static Word G[54],all;static unsigned tet[54],own[4096];
static int ln[8192],num3,nodd;
static uint64_t deg3,odddeg,st[8192];static long long stats[10];
static inline void change(int e,int z){
 int t=ln[e];ln[e]=t+z;
 if(t==3){deg3-=st[e];num3--;}
 if(t+z==3){deg3+=st[e];num3++;}
 if(t&1){odddeg-=st[e];nodd--;}else{odddeg+=st[e];nodd++;}
}
static inline void upd(int x,int y,int z,int v,int d){
 change(x+y,-d);change(x+z,-d);change(y+z,-d);
 change(x+v,d);change(y+v,d);change(z+v,d);
 change(4096+x,d);change(4096+y,d);change(4096+z,d);
 change(4096+v,3*d);
}
#define LOW 0x1111111111111ULL
static inline Word nz(Word a){Word x=a|(a>>2);return (x|(x>>1))&LOW;}
static void testA(Word A,int labels){
 stats[0]++;
 if(num3>16||nodd>32)return;
 stats[1]++;
 /* universal vertices with a=0, delta=2 must have two 3-edges and four odd edges.
    Both nonuniversal vertices have a=0, their odd count can be two instead. */
 int y=indexbit(4095^labels);
 Word ends=bit(48)|bit(4*y);
 Word wrong=nz(deg3^(2*LOW))|(nz(odddeg^(4*LOW))&~ends);
 if(bits(wrong)>6)return;
 stats[2]++;
 int budget=3,credits=3;
 loop(w,wrong){
  int i=indexbit(w),d=(deg3>>i)&15,o=(odddeg>>i)&15;
  int q=d>(o+1)/2?d:(o+1)/2;
  if(q>2)budget-=(q-1)/2;
  else if((bit(i)&ends)||credits==0)budget--;
  else credits--;
  if(budget<0)return;
 }
 stats[3]++;
 int m0=0;
 loop(t,all^A)F[m0++]=tet[indexbit(t)];
 loop(t,A){
  int i=indexbit(t);
  loop(z,G[i]&~A)F[m0++]=4096|(tet[i]&tet[indexbit(z)]);
 }
 assert(m0==64);
 screen(m0,10);
}
static void step0(Word A,Word around,Word blocked,int labels,int depth){
 while(around){
  int i=indexbit(around);around^=bit(i);blocked|=bit(i);
  unsigned v=tet[i]&~labels;
  if(!v)continue;
  unsigned face=tet[i]^v,x=face&-face,yz=face^x,y=yz&-yz,z=yz^y;
  upd(x,y,z,v,1);
  if(depth==7)testA(A|bit(i),labels|v);
  else step0(A|bit(i),around|(G[i]&~blocked),blocked,labels|v,depth+1);
  upd(x,y,z,v,-1);
 }
}
static void run1(void){
 memset(ln,0,sizeof ln);deg3=odddeg=0;num3=nodd=0;
 for(int i=0;i<54;i++)loop(x,tet[i]){
  int u=bit(indexbit(x));own[tet[i]^u]^=i;
  loop(y,x&(x-1))change(u+bit(indexbit(y)),1);
 }
 for(int i=0;i<54;i++){
  G[i]=0;loop(x,tet[i]){
   int h=tet[i]^bit(indexbit(x)),j=own[h]^i;
   assert(j<54&&(tet[i]&tet[j])==h);
   G[i]|=bit(j);
  }
 }
 for(int i=0;i<54;i++)loop(x,tet[i])own[tet[i]^bit(indexbit(x))]=0;
 for(int i=0;i<54;i++){
  for(int d=1;d>=-1;d-=2){
   loop(x,tet[i]){
    int v=bit(indexbit(x));change(4096|v,3*d);
    loop(y,x&(x-1))change(v|bit(indexbit(y)),d);
   }
   if(d==1){Word done=bit(i+1)-1;step0(bit(i),G[i]&~done,done,tet[i],1);}
  }
 }
}
int main(int argc,char**argv){
 int bucket=atoi(argv[1]),r=atoi(argv[2]);all=bit(54)-1;src=13;K=28;
 for(int f=0;f<8192;f++){
  if(pc(f)==2){loop(w,f)st[f]|=bit(4*indexbit(w));}
  if(pc(f)==4){int s=0,q=0;EACH(x,f){tri[f][s++]=f^ONE(x);EACH(z,x^ONE(x))eo[f][q++]=ONE(x)|ONE(z);}}
 }
 char line[1024];
 while(fgets(line,sizeof line,stdin)){
  char *p=line;id=(int)strtol(p,&p,10);if(id%r!=bucket)continue;
  for(int j=0;j<54;j++)tet[j]=(unsigned)strtol(p,&p,10);
  stats[4]++;run1();
 }
 fprintf(stderr,"%lld %lld %lld %lld %lld %lld\n",stats[4],stats[0],stats[1],stats[2],stats[3],counter[4][10]);
}
