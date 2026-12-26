/* Necessary link tests for s=3, N=52. Apply to complete candidate facet
   lists only. Extra missing pairs are allowed in the pretests, never
   removed from an actual completion. */
#include "linkcheck.h"
static unsigned holes3[3],available3[13][3],joint3[13][3],choices3[13],rank3order[13];
static int base3cost[13],addcost[13];
static long long linkstat[12];
static inline int covers3(unsigned v,unsigned sub){
 Figure *g=links2+v;
 if(!sub)return PC2(threes2[v])>=2&&peel2(g,mask2[v],0);
 if(!(sub&(sub-1)))return PC2(available3[v][IX2(sub)])>=3&&peel2(g,mask2[v],holes3[IX2(sub)]);
 unsigned T=0;
 EACH2(i,sub){
  unsigned h=holes3[IX2(i)];if((mask2[v]&h)!=h)return 0;T|=h;
 }
 /* A peeled disk at an unprotected degree-three tip is a single
    triangle. It cannot affect an interior-edge star. */
 unsigned S=mask2[v];
 while(PC2(S)>4){
  unsigned old=S;
  EACH2(i,S&~T)if(PC2(g->row[IX2(i)]&S)==3){S^=BS2(IX2(i));break;}
  if(old==S)break;
 }
 unsigned A[13];for(int i=0;i<13;i++)A[i]=g->row[i]&S;
 EACH2(i,sub){unsigned e=holes3[IX2(i)];EACH2(j,e)A[IX2(j)]|=e^BS2(IX2(j));}
 EACH2(i,sub){
  unsigned h=holes3[IX2(i)],common=A[IX2(h)]&A[IX2(h&(h-1))];
  if(PC2(common)<3)return 0;
  int q=0;EACH2(z,common)q+=PC2(A[IX2(z)]&common)>=2;
  if(q<3)return 0;
 }
 return 1;
}
static inline int assign3(int j,unsigned r0,unsigned r1,unsigned r2,int unitsLeft){
 if(unitsLeft<0)return 0;
 if(j==13)return 1;
 int v=rank3order[j];unsigned w=BS2(v),opts=choices3[v];
 EACH2(k,opts){
  int sub=IX2(k);
  if((sub&1)&&(PC2(r0)==3||(r0&~available3[v][0])))continue;
  if((sub&2)&&(PC2(r1)==3||(r1&~available3[v][1])))continue;
  if((sub&4)&&(PC2(r2)==3||(r2&~available3[v][2])))continue;
  if(assign3(j+1,r0|((sub&1)?w:0),r1|((sub&2)?w:0),r2|((sub&4)?w:0),unitsLeft-(!sub?addcost[v]:0)))return 1;
 }
 return 0;
}
static inline int tryLinks3(int *FF,int count,int threshold,int inserted,int restores){
 linkstat[0]++;
 assert(count==62);memset(links2,0,sizeof links2);
 for(int h=0;h<count;h++){
  unsigned f=FF[h];
  EACH2(x,f)EACH2(y,x&(x-1)){
   int i=IX2(x),j=IX2(y);unsigned t=f^BS2(i)^BS2(j);
   links2[i].row[j]|=t;links2[j].row[i]|=t;
  }
 }
 int cnt0=0,sum=0;
 for(int i=0;i<13;i++){
  unsigned mask=0,o=0,t=0;
  for(int j=0;j<13;j++){
   int h=PC2(links2[i].row[j]);
   if(!h){if(j<i){if(cnt0>=3)return 0;holes3[cnt0++]=BS2(i)|BS2(j);}continue;}
   if(h<3)return 0;
   mask|=BS2(j);if(h&1)o|=BS2(j);if(h==3)t|=BS2(j);
  }
  mask2[i]=mask;odds2[i]=o;threes2[i]=t;
  int b=(PC2(t)+1)/2,c=(PC2(o)+3)/4;if(c>b)b=c;
  if(b==1&&PC2(o)==4&&!canmatch2(&links2[i],o))b=2;
  base3cost[i]=b;sum+=b;
  addcost[i]=(b==1&&(PC2(t)!=2||(mask==(8191^BS2(i))&&PC2(o)!=4)));
 }
 if(cnt0!=3||sum>2*(count-threshold))return 0;
 linkstat[1]++;
 for(int x=0;x<13;x++){
  int v=(x+12)%13;
  int allowed=0;
  for(int j=0;j<3;j++){
   int e=holes3[j],a=IX2(e),c=IX2(e&(e-1));
   available3[v][j]=links2[v].row[a]&links2[v].row[c];
   if((mask2[v]&e)==e)allowed|=BS2(j);
  }
  unsigned opts=0;
  for(int r=0;r<=allowed;r++){
   if(r&~allowed)continue;
   if(inserted==v&&PC2(r)!=restores)continue;
   if(covers3(v,r)){
    opts|=BS2(r);
    /* Supersets are unnecessary when the zero choice is free. */
    if(!r&&!addcost[v])break;
   }
  }
  if(!opts)return 0;
  choices3[v]=opts;
  int h=x;while(h&&PC2(choices3[rank3order[h-1]])>PC2(opts)){rank3order[h]=rank3order[h-1];h--;}
  rank3order[h]=v;
 }
 linkstat[2]++;
 if(!assign3(0,0,0,0,2*(count-threshold)-sum))return 0;
 linkstat[3]++;return 1;
}
