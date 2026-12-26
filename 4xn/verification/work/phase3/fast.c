/* Specialization for q = 3, 5 missing edges, 2 in the 12-point base.
   Cover every subset of up to three restored edges that can account
   for the fall in the number of degree-three edges. */
#define main standalone_main
#include "pattern.c"
#undef main
static U kill[66];
static unsigned val[66];
static int n3,need,length[66];
static inline void visit3(int *items, int tot, int i,int j,U kill2){
 int remain=need-pc(kill2);
 unsigned x=E[i].labels|E[j].labels;
 U w=E[i].star|E[j].star;
 if(pc(w)>12||pc(x)>12)return;
 for(int h=0;h<tot;h++){
  int k=items[h];
  if((int)val[k]<remain)break;

  if((int)pc(kill2|kill[k])<need)continue;
  U A=w|E[k].star;
  if(pc(A)!=12)continue;
  unsigned labels=x|E[k].labels;
  if(pc(labels)!=12)continue;
  candidate(5,A,labels,3);
 }
}
static void small(void){
 unsigned bucket[14]={0};int item[66];U star3=0;
 n3=0;
 for(int i=0;i<66;i++){
  int h=pc(E[i].star);
  length[i]=h;
  if(h==3)star3|=E[i].star;
  kill[i]=0;
 }
 for(int i=0;i<66;i++)if(length[i]==3){
  if(n3>=42)return; /* at most 3 * (10+1) erasures plus 8 survivors, see next line */
  U z=b(n3++);
  kill[i]|=z;
  each(t,E[i].star)kill[ix[F[index(t)]^ps[i]]]|=z;
 }
 need=n3-8; 
 int max=0;
 for(int i=0;i<66;i++)if(length[i]){
   val[i]=pc(kill[i]);if((int)val[i]>max)max=val[i];
   bucket[val[i]]++;
 }
 if(3*max<need)return;
 int end[14]={0},q=0;
 for(int i=max;i>=0;i--){end[i]=q;q+=bucket[i];}
 for(int i=0;i<66;i++)if(length[i])item[end[val[i]]++]=i;
 for(int h=0;h<q;h++){
  int i=item[h];
  if(3*(int)val[i]<need)break;
  if(length[i]==8&&(int)val[i]>=need)candidate(5,E[i].star,E[i].labels,1);
  for(int z=h+1;z<q;z++){
   int j=item[z];
   if((int)(val[i]+2*val[j])<need)break;
   U kill2=kill[i]|kill[j];
   if((int)(pc(kill2)+val[j])<need)continue;
   if(pc(E[i].star|E[j].star)==10&&(int)pc(kill2)>=need
      &&pc(E[i].labels|E[j].labels)==11)
       candidate(5,E[i].star|E[j].star,E[i].labels|E[j].labels,2);
   visit3(item+z+1,q-z-1,i,j,kill2);
  }
 }
}
void start(int s,int l,int h){
 assert(s==2&&l==5&&h==5);
 source=s;lowS=l;highS=h;n=54-source;init_patterns();all=b(n)-1;

}
void collect(int row,const unsigned *arr){
 id=row;memcpy(F,arr,n*sizeof(unsigned));total++;
 for(int j=0;j<66;j++){E[j].star=0;E[j].labels=0;}
 for(int i=0;i<n;i++){
  int f=F[i];
  for(int j=0;j<6;j++){
   int e=eids[f][j];E[e].star|=b(i);E[e].labels|=f;
  }
 }
 /* Most evaluations avoid graph generation. */
 threes=0;
 for(int j=0;j<66;j++){
  int l=pc(E[j].star);E[j].l=l;
  if(l==3)threes|=B(j);
 }
 for(int i=0;i<n;i++)for(int j=0;j<4;j++)tr[L[F[i]][j]]^=i;
 for(int i=0;i<n;i++){
  int f=F[i];
  adj[i]=b(tr[L[f][0]]^i)|b(tr[L[f][1]]^i)|b(tr[L[f][2]]^i)|b(tr[L[f][3]]^i);
  for(int j=0;j<4;j++)if((tr[L[f][j]]^i)<i)tr[L[f][j]]=0;
 }
 small();
}
void summary(void){
 fprintf(stderr,"%lld",total);
 for(int j=0;j<6;j++)fprintf(stderr," %lld",cnt[5][j]);
}
