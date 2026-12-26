/* Necessary conditions when exactly two pairs are missing.
   A vertex link that arises without restorations is stacked.
   With one restoration of e, it reduces to a suspension with apices e
   by successively peeling degree-three labels other than the two apices.
   A degree-three label not touching an interior edge is incident to one
   tetrahedron in the visible ball, because its link there is a triangle.
   Therefore no guess of an order of peeling is needed. */
#include <stdint.h>
#include <stdlib.h>
#include <assert.h>
#include <string.h>
#define EACH2(i,W) for(unsigned i=(W);i;i&=i-1)
#define IX2(i) __builtin_ctz(i)
#define PC2(i) __builtin_popcount(i)
#define BS2(i) (1u<<(i))
typedef struct {unsigned short row[13];} Figure;
static Figure links2[13];
static uint16_t mask2[13],odds2[13],threes2[13],options2[13],both2[2][13];
static int hole2[2],cost2[13],order2[13];
static long long charged[12];
static inline int peel2(Figure *L,unsigned S,unsigned e){
 unsigned t=S;
 while(PC2(t)>4){
  int goback=0;
  EACH2(q,t&~e)if(PC2(L->row[IX2(q)]&t)==3){
    t^=BS2(IX2(q));goback=1;break;
  }
  if(!goback)break;
 }
 if(!e)return PC2(t)==4;
 if((t&e)!=e||PC2(t)<5)return 0;
 int a=IX2(e),b=IX2(e&(e-1));
 return (L->row[a]&L->row[b]&t)==(t^e);
}
static inline int canmatch2(Figure *L,unsigned Q){
 int a=IX2(Q);Q^=BS2(a);
 EACH2(t,Q&L->row[a]){
  unsigned z=Q^BS2(IX2(t));if(L->row[IX2(z)]&z)return 1;
 }
 return 0;
}
static inline int schedule2(int at,unsigned set0,unsigned set1,int budget){
 if(budget<0)return 0;
 if(at==13)return 1;
 int i=order2[at],b=cost2[i];unsigned op=options2[i];
 EACH2(w,op){
  int r=IX2(w),t=b;
  if(!r&&t<2&&(odds2[i]==0||PC2(threes2[i])!=2||(mask2[i]==(8191^BS2(i))&&PC2(odds2[i])!=4)))t=2;
  if((r&1)&&(PC2(set0)==3||(set0&~both2[0][i])))continue;
  if((r&2)&&(PC2(set1)==3||(set1&~both2[1][i])))continue;
  if(schedule2(at+1,set0|((r&1)?BS2(i):0),set1|((r&2)?BS2(i):0),budget-(t-b)))return 1;
 }
 return 0;
}
static int checkLinks2(int *F,int count,int threshold){
 charged[0]++;
 if(count!=63)return 0;
 memset(links2,0,sizeof links2);
 for(int h=0;h<count;h++){
  unsigned f=F[h];
  EACH2(p,f){
   int v=IX2(p);unsigned g=f^BS2(v);
   EACH2(q,g)links2[v].row[IX2(q)]|=g^BS2(IX2(q));
  }
 }
 int cnt=0,sum=0;
 for(int i=0;i<13;i++){
  unsigned mask=0,o=0,t=0;
  for(int j=0;j<13;j++){
   int h=PC2(links2[i].row[j]);
   if(!h){
    if(j<i){if(cnt>=2)return 0;hole2[cnt++]=BS2(i)|BS2(j);}
    continue;
   }
   if(h<3)return 0;
   mask|=BS2(j);if(h&1)o|=BS2(j);if(h==3)t|=BS2(j);
  }
  mask2[i]=mask;odds2[i]=o;threes2[i]=t;
  int b=(PC2(t)+1)/2,c=(PC2(o)+3)/4;if(b<c)b=c;
  if(b==1&&PC2(o)==4&&!canmatch2(&links2[i],o))b=2;
  cost2[i]=b;sum+=b;
 }
 if(sum>2*(count-threshold)||cnt!=2)return 0;
 charged[1]++;
 for(int i=0;i<13;i++){
  unsigned mask=mask2[i];Figure *g=links2+i;
  int opt=0;
  if(PC2(threes2[i])>=2&&peel2(g,mask,0))opt=1;
  int dbl=1;
  for(int k=0;k<2;k++){
   unsigned h=hole2[k];int a=IX2(h),c=IX2(h&(h-1));
   unsigned common=g->row[a]&g->row[c];
   both2[k][i]=common;
   if((mask&h)!=h){dbl=0;continue;}
   if(PC2(common)>=3&&peel2(g,mask,h))opt|=BS2(1<<k);
   /* With two restorations, both edge endpoints see the entire link
      cycle in the augmented ball graph. */
   unsigned u=g->row[a],v=g->row[c],e=hole2[k^1];
   if(e&BS2(a))u|=e^BS2(a);
   if(e&BS2(c))v|=e^BS2(c);
   if(PC2(u&v)<3)dbl=0;
  }
  if(dbl)opt|=8;
  if(!opt)return 0;
  options2[i]=opt;
  int h=i;while(h&&PC2(options2[order2[h-1]])>PC2(opt)){order2[h]=order2[h-1];h--;}
  order2[h]=i;
 }
 charged[2]++;
 if(!schedule2(0,0,0,2*(count-threshold)-sum))return 0;
 charged[3]++;
 return 1;
}
