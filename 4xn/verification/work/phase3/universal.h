/* Local necessary tests for a 13-vertex incidence list, up to six misses.
   No inference from a failed sufficient test is used. Ranges over every
   possible set R of missing edges restored by the deletion of a vertex.
   When choices are ordered by inclusion, only inclusion-minimal sets of
   each cost need be kept for the upper bounds on co-restorations. */
#include "linkcheck.h"
static unsigned misses[6],mutual[13][6],possible[13][64],nw13[13],priority13[13],rs13[6];
static int dcost[13],ns13,boundsQ,capsV[13];
static long long ufreq[20];
static inline int supported(int v,int group){
 Figure *g=links2+v;
 if(group==0)return PC2(threes2[v])>=2&&peel2(g,mask2[v],0);
 if(!(group&(group-1))){
  int e=misses[IX2(group)];
  return PC2(mutual[v][IX2(group)])>=3&&peel2(g,mask2[v],e);
 }
 unsigned protect=0,S=mask2[v];
 EACH2(m,group)protect|=misses[IX2(m)];
 /* Peel non-endpoint tips; the disk at such a label has three boundary
    vertices and no interior vertices, so the label is in a single cell. */
 for(;;){
  unsigned old=S;
  EACH2(q,S&~protect)if(PC2(g->row[IX2(q)]&S)==3){S^=BS2(IX2(q));break;}
  if(S==old)break;
 }
 if(PC2(S)<5)return 0;
 unsigned ad[13];EACH2(q,S)ad[IX2(q)]=g->row[IX2(q)]&S;
 EACH2(m,group){
  unsigned e=misses[IX2(m)];
  EACH2(j,e)ad[IX2(j)]|=e^BS2(IX2(j));
 }
 EACH2(m,group){
  unsigned e=misses[IX2(m)],I=ad[IX2(e)]&ad[IX2(e&(e-1))];
  if(PC2(I)<3)return 0;
  int k=0;EACH2(j,I)k+=PC2(ad[IX2(j)]&I)>=2;
  if(k<3)return 0;
 }
 return 1;
}
static inline int matchingO(Figure *f,unsigned T){
 if(!T)return 1;
 int v=IX2(T);T^=BS2(v);
 EACH2(t,f->row[v]&T)if(matchingO(f,T^BS2(IX2(t))))return 1;
 return 0;
}
static int allocate13(int j,int slack){
 if(slack<0)return 0;
 if(j==13)return 1;
 int v=priority13[j];
 for(unsigned m=0;m<nw13[v];m++){
  unsigned r=possible[v][m];int fail=0;
  EACH2(a,r){int k=IX2(a);if(PC2(rs13[k])>=3||(rs13[k]&~mutual[v][k])){fail=1;break;}}
  if(fail)continue;
  EACH2(a,r)rs13[IX2(a)]|=BS2(v);
  if(allocate13(j+1,slack-(r?0:dcost[v])))return 1;
  EACH2(a,r)rs13[IX2(a)]^=BS2(v);
 }
 return 0;
}
static int check13(int *FF,int count,int goal,int root,int rCount,int qmax,int bmax,int noZ){
 ufreq[0]++;
 assert(count>=59&&count<=65);
 memset(links2,0,sizeof links2);
 for(int h=0;h<count;h++){
  unsigned f=FF[h];EACH2(x,f)EACH2(y,x&(x-1)){
   int i=IX2(x),j=IX2(y);unsigned t=f^BS2(i)^BS2(j);
   links2[i].row[j]|=t;links2[j].row[i]|=t;
  }
 }
 int nMissing=0,sum=0;
 for(int v=0;v<13;v++){
  unsigned mask=0,o=0,t=0;
  for(int j=0;j<13;j++){
   int k=PC2(links2[v].row[j]);
   if(!k){if(j<v){if(nMissing>=6)return 0;misses[nMissing++]=BS2(v)|BS2(j);}continue;}
   if(k<3)return 0;
   mask|=BS2(j);if(k&1)o|=BS2(j);if(k==3)t|=BS2(j);
  }
  int hole=12-PC2(mask);if(hole>bmax)return 0;
  capsV[v]=hole&&qmax?qmax-hole:6;
  if(capsV[v]<0)return 0;
  mask2[v]=mask;odds2[v]=o;threes2[v]=t;
  int b=(PC2(t)+1)/2,c=(PC2(o)+3)/4;if(b<c)b=c;
  if(b>0&&PC2(o)==4*b&&!matchingO(&links2[v],o))b++;
  if(!b&&noZ)b++;
  dcost[v]=(b==1&&(PC2(t)!=2||(!(hole&1)&&PC2(o)!=4)));
  sum+=b;if(sum>2*(count-goal))return 0;
 }
 if(nMissing!=65-count)return 0;
 ufreq[1]++;
 for(int j=0;j<13;j++){
  int v=12-j,mask=mask2[v],allowed=0;
  for(int i=0;i<nMissing;i++){
   int e=misses[i],a=IX2(e),c=IX2(e&(e-1));
   mutual[v][i]=links2[v].row[a]&links2[v].row[c];
   if((mask&e)==e)allowed|=BS2(i);
  }
  nw13[v]=0;
  for(int A=0;A<=allowed;A++)if(!(A&~allowed)){
   if(root==v&&rCount>=0&&PC2(A)!=rCount)continue;
   if(PC2(A)>capsV[v])continue;
   int reject=0;
   if(A)for(unsigned k=0;k<nw13[v];k++){
    unsigned S=possible[v][k];if(S&&!(S&~A)){reject=1;break;}
   }
   if(reject||!supported(v,A))continue;
   possible[v][nw13[v]++]=A;if(!A&&!dcost[v])break;
  }
  if(!nw13[v])return 0;
  int k=j;while(k&&nw13[priority13[k-1]]>nw13[v]){priority13[k]=priority13[k-1];k--;}
  priority13[k]=v;
 }
 ufreq[2]++;
 memset(rs13,0,sizeof rs13);
 if(!allocate13(0,2*(count-goal)-sum))return 0;
 ufreq[3]++;return 1;
}
