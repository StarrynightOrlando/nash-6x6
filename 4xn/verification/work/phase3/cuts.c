/* 33 planes, each with a Gale vector at one of the three roots and
   another label.  Its eleven nonzero signs give 2^10 partitions up
   to simultaneous reversal. A positive dependence must meet both
   sides. At a projected-full root a singleton omission also splits
   across any plane through that root. Every root may be assumed to
   have at most one singleton omission when u<=5 and Z is a clique:
   use three least omission counts; one is zero. */
enum { NPL=33 };
typedef struct {U val[NPL][2][16];} Domains;
static Domains *domains[3];
static unsigned pairCuts[NPL];
static U failAt[NPL][8192][16];
static unsigned long long cutoff[8];
static void cutinit(void){
 int n=0;
 for(unsigned e=0;e<8192;e++)if(pc(e)==2&&e>=1024&&pc(e>>10)==2)pairCuts[n++]=e;
 for(unsigned e=0;e<8192;e++)if(pc(e)==2&&pc(e>>10)==1)pairCuts[n++]=e;
 assert(n==NPL);
 for(int j=0;j<NPL;j++){
  unsigned signs[13],r=0;
  for(int x=0;x<13;x++)if(!(pairCuts[j]&b(x)))signs[x]=1<<(r++);else signs[x]=0;
  assert(r==11);
  for(unsigned f=0;f<8192;f++)if(pc(f)==4){
   int m=0;each(t,f)m|=signs[ix(t)];
   for(int a=0;a<1024;a++)if((a&m)==m||!(a&m))failAt[j][f][a>>6]|=b(a&63);
  }
 }
}
static void cutprep(int slot,int row,Choice *a){
 if(row==0){
  domains[slot]=realloc(domains[slot],(size_t)lengths[slot]*sizeof(Domains));
  assert(domains[slot]);
 }
 Domains *D=domains[slot]+row;
 for(int k=0;k<NPL;k++){
  U hit[16]={0},twice[16]={0},fixed[16]={0};
  int active=!!(pairCuts[k]&b(a->root));
  for(int x=0;x<a->nt;x++){
   unsigned t=a->tets[x];U *bad=failAt[k][t];
   if(active||pc(t>>10)>=2){
    for(int i=0;i<16;i++)fixed[i]|=bad[i];
   }else{
    for(int i=0;i<16;i++){twice[i]|=hit[i]&bad[i];hit[i]|=bad[i];}
   }
  }
  for(int i=0;i<16;i++){
   D->val[k][0][i]=~(fixed[i]|hit[i]);
   D->val[k][1][i]=~(fixed[i]|twice[i]);
  }
 }
}
static int cutfilter(Choice *a,Choice *c,Choice *d,int nbad){
 Domains *u=domains[0]+(a-allChoices[0]),*v=domains[1]+(c-allChoices[1]),*w=domains[2]+(d-allChoices[2]);
 unsigned free=7;int zero=1;cutoff[0]++;
 for(int k=0;k<NPL;k++){
  U (*A)[16]=u->val[k],(*C)[16]=v->val[k],(*D)[16]=w->val[k];
  U all=0;
  for(int i=0;i<16;i++)all|=A[0][i]&C[0][i]&D[0][i];
  if(all)continue;
  zero=0;
  U x=0,y=0,z=0;
  for(int i=0;i<16;i++){
   x|=A[0][i]&C[1][i]&D[1][i];y|=C[0][i]&D[1][i]&A[1][i];z|=D[0][i]&A[1][i]&C[1][i];
  }
  free&=!!x|((!!y)<<1)|((!!z)<<2);
  if(!free)return 0;
 }
 cutoff[1]++;cutoff[2]+=zero;
 return zero?2:1;
}
