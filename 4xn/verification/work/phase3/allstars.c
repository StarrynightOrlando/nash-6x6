/* Direct union enumeration independent of the list of sphere templates.
   A base edge of valence three ceases to have valence three only when
   it is itself restored or occurs opposite a restored edge. */
#define main standalone_main
#include "pattern.c"
#undef main
static U kill[66],ever;
static int n3,need,order[66],val[66],cnt_edges,cap,baseD,drop,Bmax;
static long long calls[7];
static inline void attempt(int depth,int from,U A,int labels,U del){
 calls[depth]++;
 const int missing=need-(int)pc(del),can=cap-depth,prev=pc(del);
 for(int h=from;h<cnt_edges;h++){
  int i=order[h];
  if(val[i]*can<missing || (prev+val[i]*can<need+2 && prev+val[i]*(can-1)<need && highS>lowS))break;
  U K=del|kill[i];int benefit=pc(K);
  if(benefit+(can-1)*val[i]<need || (benefit+(can-1)*val[i]<need+2 && (can==1 || benefit+(can-2)*val[i]<need) && highS>lowS))continue;
  U W=A|E[i].star;int q=pc(W);
  if(q>Bmax)continue;
  int L=labels|E[i].labels,a=depth+1;
  int s=9+2*a+source-q;
  if(s>=lowS&&s<=highS && s>=source+a && benefit>=n3-2*(9-s) && pc(L)==12+a+source-s)
    candidate(s,W,L,a);
  if(a<cap)attempt(a,h+1,W,L,K);
 }
}
void start(int s,int l,int h){
 source=s;lowS=l;highS=h;n=54-source;init_patterns();all=b(n)-1;
 cap=highS-source;Bmax=9+cap;
}
void collect(int row,const unsigned *arr){
 id=row;memcpy(F,arr,n*sizeof(unsigned));total++;
 for(int j=0;j<66;j++){E[j].star=0;E[j].labels=0;kill[j]=0;}
 for(int i=0;i<n;i++){
  int f=F[i];
  for(int j=0;j<6;j++){
   int e=eids[f][j];E[e].star|=b(i);E[e].labels|=f;
  }
 }
 threes=0;n3=0;
 for(int j=0;j<66;j++){
  int l=pc(E[j].star);E[j].l=l;assert(l<=10);
  if(l==3){
   threes|=B(j);
   if(n3>=63)return;
   U z=b(n3++);
   kill[j]|=z;
   each(t,E[j].star)kill[ix[F[index(t)]^ps[j]]]|=z;
  }
 }
 need=n3-2*(9-lowS);if(need>cap*10)return;
 int freq[12]={0},mx=0;
 for(int i=0;i<66;i++)if(E[i].l){val[i]=pc(kill[i]);if(val[i]>mx)mx=val[i];freq[val[i]]++;}
 if(mx*cap<need)return;
 int end[12]={0};cnt_edges=0;
 for(int i=mx;i>=0;i--){end[i]=cnt_edges;cnt_edges+=freq[i];}
 for(int i=0;i<66;i++)if(E[i].l)order[end[val[i]]++]=i;
 for(int i=0;i<n;i++)for(int j=0;j<4;j++)tr[L[F[i]][j]]^=i;
 for(int i=0;i<n;i++){
  int f=F[i];adj[i]=0;
  for(int j=0;j<4;j++){
   int t=L[f][j],k=tr[t]^i;
   assert(k>=0&&k<n&&k!=i&&(f&F[k])==(unsigned)t);
   adj[i]|=b(k);if(k<i)tr[t]=0;
  }
 }
 attempt(0,0,0,0,0);
}
void summary(void){
 fprintf(stderr,"%lld",total);for(int j=0;j<=4;j++)fprintf(stderr," %lld",calls[j]);
 for(int s=lowS;s<=highS;s++)for(int j=0;j<6;j++)fprintf(stderr," %lld",cnt[s][j]);
}
#ifdef MAIN
int main(int argc,char**argv){
 int bucket=atoi(argv[1]),m=atoi(argv[2]),lim=argc>=7?atoi(argv[6]):1000000000;
 start(atoi(argv[3]),atoi(argv[4]),atoi(argv[5]));
 char line[2048];
 while(fgets(line,sizeof line,stdin)){
  char *p=line;id=(int)strtol(p,&p,10);if(id%m!=bucket)continue;
  unsigned masks[54];
  for(int j=0;j<n;j++){masks[j]=(unsigned)strtol(p,&p,10);assert(masks[j]<4096&&pc(masks[j])==4);}
  collect(id,masks);if(total>=lim)break;
 }
 summary();fputc('\n',stderr);
}
#endif
