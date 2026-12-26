/* Ten planar labels. Boundary 0..6. The triangles at 06 have successive
   third vertices 7,8,9. This file builds a finite abstract flip graph. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <assert.h>
#ifdef NDEBUG
#error Assertions must remain enabled
#endif
typedef uint64_t U;
#define b(x) (1ULL<<(x))
#define low(x) __builtin_ctzll(x)
#define pc(x) __builtin_popcountll(x)
#define one(x) ((x)&(-(x)))
#define each(a,y) for(U a=(y);a;a&=a-1)
enum {LIM=180000,MAXMOV=24,HASH=1<<20,UV=65,END=512,FIRST=128};
typedef struct {
 U add;
 unsigned short quad,rm,out,main[2];
 int next;
 uint8_t cmd;
} Step;
typedef struct{
 U edges;
 unsigned short tri[11],v,q,uv,cap[2];
 int n,ns;
 Step step[MAXMOV];
} State;
static int edge[45],eid[1024],tab[HASH],num;
static U eg[1024],incident[1024];
static State S[LIM];
static unsigned hashkey(const int *f,int n){
 unsigned ret=0;
 for(int i=0;i<n;++i)ret=ret*10007u+f[i];
 return ((ret*2654435761u)>>12)&(HASH-1);
}
static int get(int *f,int n){
 for(int i=1;i<n;i++){
  int x=f[i],j=i;
  while(j>0&&f[j-1]>x){f[j]=f[j-1];j--;}
  f[j]=x;
 }
 unsigned key=hashkey(f,n);
 for(;tab[key];key=(key+1)&(HASH-1)){
  int id=tab[key];State *a=&S[id];
  if(a->n!=n)continue;
  int i=0;
  while(i<n&&a->tri[i]==f[i])++i;
  if(i==n)return id;
 }
 assert(num+1<LIM);
 int id=tab[key]=++num;State *a=&S[id];
 a->n=n;
 for(int i=0;i<n;i++){
  int t=a->tri[i]=f[i];
  a->v|=t;a->edges|=eg[t];
  if((t&UV)==UV){a->uv=1<<i;a->q=t^UV;}
 }
 assert(a->uv&&n==2*pc(a->v)-9);
 return id;
}
static void connect(int i,int rm,int quad){
 State *x=S+i;
 Step *m=x->step+x->ns++;
 assert(x->ns<=MAXMOV);
 int f[12],n=0;
 int old[3],new[3],a=0,d=0;
 for(int j=0;j<x->n;j++)if(!(rm&b(j)))f[n++]=x->tri[j];
 else old[a++]=x->tri[j];
 each(u,quad){
  int t=quad^one(u),isold=0;
  for(int j=0;j<a;j++)if(old[j]==t)isold=1;
  if(!isold)f[n++]=new[d++]=t;
 }
 assert(a+d==4);
 m->next=get(f,n);State *y=S+m->next;
 m->rm=rm;m->quad=quad;
 m->add=y->edges&~x->edges;
 assert(pc(m->add)==(d==3?3:d==2?1:0));
 for(int j=0;j<n;j++)
  for(int z=0;z<d;z++)if(f[j]==new[z])m->out|=1<<j;
 assert(pc(m->out)==d);
 if(rm&x->uv){
  assert(quad==(UV|x->q|y->q));
  m->cmd=1;
  for(int u=0;u<2;u++){
   int tri=quad^(u?1:64);
   int pos=0;
   for(int j=0;j<x->n;j++)if(x->tri[j]==tri)pos=1<<j;
   for(int j=0;j<y->n;j++)if(y->tri[j]==tri)pos=(1<<j)|0x8000;
   assert(pos);m->main[u]=pos;
  }
 }
}
static void plane(int i){
 State *x=S+i;
 for(int a=0;a<x->n;a++){
  int t=x->tri[a];
  for(int c=0;c<a;c++){
   int u=x->tri[c];
   int e=t&u;
   if(pc(e)==2&&!(eg[t^u]&x->edges))
    connect(i,b(a)|b(c),t|u);
  }
  each(z,1023^x->v)connect(i,b(a),t|one(z));
 }
 each(z,x->v&896){
  int rm=0,m=0;
  for(int a=0;a<x->n;a++)if(x->tri[a]&one(z)){rm|=b(a);m|=x->tri[a];}
  if(pc(rm)==3){assert(pc(m)==4);connect(i,rm,m);}
 }
 for(int j=0;j<x->n;j++){
  int t=x->tri[j];
  for(int h=0;h<6;h++)if((t&(3<<h))==(3<<h))
   x->cap[!(h&1)]|=1<<j;
  if((t&(1|x->q))==(1|x->q)&&!(x->uv&b(j)))x->cap[0]|=1<<j;
  if((t&(64|x->q))==(64|x->q)&&!(x->uv&b(j)))x->cap[1]|=1<<j;
 }
}
static void init(void){
 int n=0;
 for(int m=0;m<1024;m++)if(pc(m)==2){edge[n]=m;eid[m]=n++;}
 for(int m=0;m<1024;m++)for(int j=0;j<45;j++){
  if((edge[j]&m)==edge[j])eg[m]|=b(j);
  if(edge[j]&m)incident[m]|=b(j);
 }
 int f[5]={7,13,25,49,97};
 get(f,5);
 for(int i=1;i<=num;i++)plane(i);
}
/* Endpoint signs for the exactly-two-per-label case. */
typedef struct {int state; short code,plus,minus;int next;} End;
static End ends[150000];static int lists[1024*1024],numEnd;
static int arc[7];
static int flags[11][3],face[11][3];
static void arcs(State*x){
 for(int i=0;i<x->n;i++)if(!(b(i)&x->uv)){
  int k=0;
  each(p,x->tri[i]){
   int e=x->tri[i]^one(p),flag=-1;
   for(int a=0;a<6;a++)if(e==(3<<a))flag=((a&1)?-2:-3);
   if(e==(1|x->q))flag=-2;
   if(e==(64|x->q))flag=-3;
   if(flag==-1)for(int j=0;j<x->n;j++)if(j!=i&&(x->tri[j]&e)==e){flag=j;break;}
   assert(flag!=-1);
   flags[i][k]=flag;face[i][k++]=low(p);
  }
 }
}
static void endpoint(int id,int m,int a,int signs,int paired){
 State*x=S+id;
 int plus=0,minus=0,upper=0,xsign=0;
 each(e,m){
  int i=low(e),pos=0,neg=0;
  for(int j=0;j<3;j++){
   int u=flags[i][j],good;
   if(u<0)good=u==-2;
   else if(m&b(u))good=(i<u)^paired;
   else good=!(signs&b(u));
   if(good)pos|=b(face[i][j]);else neg|=b(face[i][j]);
  }
  if(!pos||!neg||(plus&pos)||(minus&neg))return;
  plus|=pos;minus|=neg;
  if(pc(pos)==1){upper|=b(i);xsign++;}
 }
 if(xsign!=1)return;
 int t=1024*plus+minus;
 assert(pc(plus)==3&&pc(minus)==3);
 assert(numEnd+1<150000);
 ends[++numEnd]=(End){id,signs|upper,plus,minus,lists[t]};lists[t]=numEnd;
}
static void complete(int id,int m,int known,int signs){
 State*x=S+id;
 int prev=0,lastedge=0;
 do{
  prev=known;
  for(int j=0;j<x->n;j++)if(!((x->uv|m)&b(j))){
   int p=0,q=0;
   for(int h=0;h<3;h++){
    int u=flags[j][h];
    if(u==-2)p=1;
    else if(u==-3)q=1;
    else if(known&b(u)){
     if(signs&b(u))q=1;else p=1;
    }
   }
   if((p&&q)||(p&&(known&b(j))&&!(signs&b(j)))||(q&&(signs&b(j))))return;
   if(p||q)known|=b(j);
   if(p)signs|=b(j);
  }
 }while(known!=prev);
 int rem=((1<<x->n)-1)&~(known|m|x->uv);
 if(rem){
  complete(id,m,known|one(rem),signs);
  complete(id,m,known|one(rem),signs|one(rem));
  return;
 }
 endpoint(id,m,0,signs,0);
 int t=low(m);
 for(int j=0;j<3;j++)if(flags[t][j]>=0&&(m&b(flags[t][j]))){endpoint(id,m,0,signs,1);break;}
}
static void endstates(int q,int nv){
 for(int i=1;i<=num;i++){
  State*x=S+i;
  if(x->q!=q||pc(x->v)!=nv)continue;
  arcs(x);
  int outer=((1<<x->n)-1)^x->uv;
  each(a,outer)each(d,a&(a-1))complete(i,one(a)|one(d),0,0);
 }
}
static int XN,YN,lim,goals,stepCap=0;
static long long cnt[35][10],hits,nodes;

static int path[32],first;
static inline int transfer(Step*m,int a){
 unsigned int src=~(unsigned)m->rm,dst=~(unsigned)m->out;
 int ret=0;
 while(a&src){
  if(a&one(src))ret|=one(dst);
  src&=src-1;dst&=dst-1;
 }
 return ret;
}
static U update(State*x,Step*m,U blocked){
 each(h,blocked)if(x->step[low(h)].rm&m->rm)blocked^=one(h);
 U val=0;
 if(blocked){
  State*y=S+m->next;
  each(h,blocked){
   int q=x->step[low(h)].quad;
   for(int k=0;k<y->ns;k++)if(q==y->step[k].quad&&pc(x->step[low(h)].rm)==pc(y->step[k].rm)){val|=b(k);break;}
  }
 }
 return val;
}

static long long survive[3],blockedCount[3];
static void walk(int v,int a,int dep,int budget,U used,int ever,U disabled,int plus,int minus){
 State*x=S+v;

 cnt[dep][budget]++;nodes++;
 if(!budget){
  int t=(1023^minus)*1024+(1023^plus);
  U retired=used&~x->edges;int gone=ever&~x->v,required=1023^ever;
  int ok=0;blockedCount[0]++;
  for(int j=lists[t];j;j=ends[j].next){
   if(ends[j].state==v&&ends[j].code==a&&!dep){
    ok=1;break;
   }
   State*y=S+ends[j].state;
   if(dep&&!(y->edges&retired)&&!(gone&y->v)&&!(required&~y->v)){ok=1;break;}
  }
  if(!ok)return;
  survive[0]++;
 }
 if(!dep){
  if(x->q!=END||pc(x->v)!=YN||ever!=1023||budget)return;
  hits++;
  {
   printf("0");
   for(int l=0;l<6;l++){
    printf(" %d",4096|1024|(3<<l));printf(" %d",4096|2048|(3<<l));
   }
   int q[5]={1024,128,256,512,2048};
   for(int l=0;l<4;l++){
    printf(" %d",4096|1|q[l]|q[l+1]);printf(" %d",4096|64|q[l]|q[l+1]);
   }
   for(int l=0;l<S[first].n;l++)if(!(b(l)&S[first].uv))printf(" %d",1024|S[first].tri[l]);
   for(int l=0;l<S[v].n;l++)if(!(b(l)&S[v].uv))printf(" %d",2048|S[v].tri[l]);
   for(int i=stepCap;i;i--)if((path[i]&65)!=65)printf(" %d",path[i]);putchar('\n');
  }
  return;
 }
 int enter=10-pc(ever),dis=pc(x->v)+enter-YN;
 if(dep<enter+dis)return;
 int lost=ever&~x->v;
 if(pc(incident[lost]&~used)>goals)return;
 if(lost&~(plus&minus))return;
 for(int k=0;k<x->ns;k++){
  if(disabled&b(k))continue;
  Step*m=x->step+k;
  State*y=S+m->next;
  if((m->add&used)||(y->v&lost))continue;
  if(m->cmd&&y->q!=2*x->q)continue;
  if(pc(m->rm)==3&&(!dis||((x->v^y->v)>=y->q)))continue;
  int same=(a&m->rm)==0||(a&m->rm)==m->rm;
  if(!same&&!m->cmd&&budget==0)continue;
  U blocked=update(x,m,disabled);
  disabled|=b(k);
  path[dep]=m->quad;
  int sig=transfer(m,a);
  if(!m->cmd){
   int active=same?((a&m->rm)?0:m->out):-1;
   if(same)walk(m->next,sig|active,dep-1,budget,used|m->add,ever|y->v,blocked,plus,minus);
   if(budget&&!(m->quad&plus&minus)){
    int p=0;each(l,m->rm&~a)p|=m->quad^x->tri[low(l)];
    if(pc(p)>2||pc(a&m->rm)>2||(plus&p))continue;
    for(int u=m->out;;u=(u-1)&m->out){
     if(pc(u)+pc(p)==2){
      int d=p;each(l,u)d|=m->quad^y->tri[low(l)];
      if(!(d&plus)&&!((m->quad^d)&minus))
       walk(m->next,sig|u,dep-1,budget-1,used|m->add,ever|y->v,blocked,plus|d,minus|(m->quad^d));
     }
     if(!u)break;
    }
   }
  }else{
   int preset=sig,fail=0;
   for(int i=0;i<2;i++){
    int p=m->main[i]&0x7fff,sign=(x->q==FIRST)^i;
    if(m->main[i]&0x8000){
     if(sign)preset|=p;
    }else if((!!(p&a))==sign)fail++;
   }
   if(!fail)walk(m->next,preset,dep-1,budget,used|m->add,ever|y->v,blocked,plus,minus);
  }
 }
}
static void check(int a,int d){
 numEnd=0;hits=nodes=0;memset(lists,0,sizeof lists);
 int miss=7;lim=6;XN=7+a;YN=7+d;

 goals=miss-2-(10-XN)-(10-YN);
 stepCap=65-miss-20-(2*XN-10)-(2*YN-10)+2;
 int nstarts=0;
 assert(goals>=0&&lim==6);
 endstates(END,YN);int terminal=numEnd;
 endstates(FIRST,XN);
 memset(lists,0,sizeof lists);
 for(int j=1;j<=terminal;j++){
  int t=1024*ends[j].plus+ends[j].minus;
  ends[j].next=lists[t];lists[t]=j;
 }
 for(int j=terminal+1;j<=numEnd;j++){
  first=ends[j].state;State*x=S+first;nstarts++;
  walk(first,ends[j].code,stepCap,2,x->edges,x->v,0,ends[j].plus,ends[j].minus);

 }
 fprintf(stderr,"mixed %d %d %d %d %lld %lld\n",a,d,nstarts,terminal,nodes,hits);
 fflush(stdout);
}
int main(void){
 init();
 fprintf(stderr,"topologies %d\n",num);
 for(int a=1;a<=3;a++)for(int d=a;d<=3;d++)check(a,d);
 return 0;
}
