/* At s=4 with one missing neighbor and three restored edges.
   Include all three complete stars and then any connected completion on
   eleven labels with eleven cells, without a shellability assumption. */
#include "rapid.c"
static U near[66];
static unsigned support[66];
static V toggles[66];
static long long counts3[8];

static inline void final(U w,U front,V parity,U e){
 counts3[3]++;
 if(pcV(parity)>4*cap)return;
 U mask=w&-w,visited=0;
 int deg=0;
 while(mask){
  int i=ix(mask);mask^=b(i);visited|=b(i);
  U z=adj[i]&w;
  deg+=pc(z);mask|=z&~visited;
 }
 if(visited!=w||deg!=26)return;
 counts3[4]++;
 /* No additional restored edge is permitted. */
 int recovered=0;
 for(int k=0;k<66;k++)if(!(cellEdge[k]&~w))recovered++;
 if(recovered!=3)return;
 counts3[5]++;
 /* Exclude disconnected pieces around boundary labels or edges.
    Instead of assuming this, generate a complete incidence check for
    survivors of the quick numerical conditions. */
 for(int j=0;j<66;j++){
  U in=cellEdge[j]&w;if(!in||in==cellEdge[j])continue;
  int deg=0;each(t,in)deg+=pc(adj[ix(t)]&in);
  if(deg!=2*(pc(in)-1))return;
 }
 for(int j=0;j<12;j++){
  U in=cellV[j]&w;if(!in)continue;
  int deg=0;each(t,in)deg+=4-pc(adj[ix(t)]&w)-!!(!(adj[ix(t)]&w&~cellV[j]));
  if(deg!=pc(in)+2-2*(int)pc(e&(b(j)|b(j+12)|b(j+24))))return;
 }
 counts3[6]++;
 test(w,parity,e);
}
static void fill(U w,U frontier,U blocked,unsigned labels,V parity,U e,int left,int n){
 /* A completion is connected, so it must extend the component of
    the first tetrahedron. This also applies when that is all of w. */
 U reached=w&-w,seen=0,border=0;
 while(reached){
  U next=0;
  each(t,reached)next|=adj[ix(t)];
  seen|=reached;border|=next;
  reached=next&w&~seen;
 }
 frontier=border&~blocked;
 while(frontier){
  int i=ix(frontier);frontier^=b(i);blocked|=b(i);
  if(n==1 && ((w&~seen)&~adj[i])){
   U hit=(w&~seen)&adj[i],rem=(w&~seen)&~adj[i];
   while(hit&&rem){U q=0;each(t,hit)q|=adj[ix(t)];hit=q&rem;rem^=hit;}
   if(rem)continue;
  }
  unsigned v=tet[i]&~labels;
  if((!v&&left==n)||(v&&!left))continue;
  if(n==1)final(w|b(i),0,parity^chg[i],e);
  else fill(w|b(i),frontier|(adj[i]&~blocked),blocked,labels|v,parity^chg[i],e,left-!!v,n-1);
 }
}
static void rankthree(void){
 for(int i=0;i<66;i++){
  near[i]=0;support[i]=0;toggles[i]=0;
  each(t,cellEdge[i]){
   int h=ix(t);near[i]|=adj[h];support[i]|=tet[h];toggles[i]^=chg[h];
  }
 }
 for(int i=0;i<66;i++)for(int j=0;j<i;j++){
  U x=cellEdge[i]|cellEdge[j];
  if(pc(x)>11)continue;
  unsigned v=support[i]|support[j];
  if(pc(v)>11)continue;
  V p=oldpar^toggles[i]^toggles[j];
  each(t,cellEdge[i]&cellEdge[j])p^=chg[ix(t)];
  for(int k=0;k<j;k++){
   U w=x|cellEdge[k];int h=pc(w);
   if(h>11)continue;
   counts3[0]++;
   unsigned labels=v|support[k];int l=pc(labels);
   if(l>11||l<h)continue;
   counts3[1]++;
   U m=(near[i]|near[j]|near[k])&~w;
   V pp=p^toggles[k];each(t,x&cellEdge[k])pp^=chg[ix(t)];
   U e=pair[i]|((U)pair[j]<<12)|((U)pair[k]<<24);
   if(h==11)final(w,m,pp,e);
   else fill(w,m,w,labels,pp,e,11-l,11-h);
  }
 }
}
int main(int argc,char **argv){
 assert(argc>=4);int bucket=atoi(argv[1]),m=atoi(argv[2]),lim=argc>=5?atoi(argv[4]):1000000000;
 start(0,atoi(argv[3]),atoi(argv[3])==26?141:41);d=11;cycles=3;target=11;
 char ln[1024];while(fgets(ln,sizeof ln,stdin)){
  char *p=ln;id=(int)strtol(p,&p,10);if(id%m!=bucket)continue;
  unsigned B0[54];
  for(int j=0;j<n;j++)B0[j]=(unsigned)strtol(p,&p,10);
  assert(!strtol(p,&p,10));setBase(id,B0);rankthree();if(counts[0]>=lim)break;
 }
 summary();for(int i=0;i<7;i++)fprintf(stderr,"%lld ",counts3[i]);fputc('\n',stderr);
}
