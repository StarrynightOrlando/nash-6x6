/* Upper-bound exploration. C++20 with -O3 -UNDEBUG.
   Use the general small-table construction and substitute anchored shelling.
*/
#define main tableMain
#include "../../proofs/upper6/extend.cpp"
#include "atlas.h"
#undef main
namespace sh {
constexpr int T=1<<18;
U mem[T],ngh[48][32]; // at most moderate small bitsets
uint32_t ep[T],epoch;
U up[48][32];
I opp[48][32],mi[48][32]; int rm[48][32];
int qmin=0,qmax,base=42;
long long num[32],hist[32][60];
static inline bool duplicate(U s){
    U h=(s*0x9e3779b97f4a7c15ull)>>(64-18);
    // evictions never eliminate a different value
    for(int i=0;i<5;i++){
        auto g=(h+i)&(T-1);
        if(ep[g]!=epoch){ep[g]=epoch;mem[g]=s;return false;}
        if(mem[g]==s)return true;
    }
    mem[h]=s;return false;
}
void make(){
  for(int j=0;j<nf;j++){
     int id=0;
     for(U x=adj[j];;x=(x-1)&adj[j]){
       I u=0;
       FOR(a,x)u|=K[j]^excl[j][IX(a)];
       int k=0,t=0;
       FOR(a,adj[j]){if(LO(a)&x)k|=1<<t;t++;}
       mi[j][k]=u;
       up[j][k]=star[u]; // not allowed if touched previously
       rm[j][k]=PC(u);
       if(!x)break;
     }
  }
}
static inline int gather(U x,U z){
#if defined(__BMI2__)
    return __builtin_ia32_pext_di(x,z);
#else
    int j=0,e=0;FOR(t,z){if(LO(t)&x)e|=1<<j;j++;}return e;
#endif
}
int finalgoal=0;
#include "sh40.inc"
static inline void done(U A,int n,I vertices,int nr,int q,int penalty){
    if(q<qmin||q>qmax||n>capTable[q])return;
    num[2]++;
    int u=n+2*m-6;
    int lower=max(0,u-2*q); // all other vertices must reach this
    int r[11],v[11]; int restorers=(M>=8?4:5)*q-penalty;
    int d0=0;
    for(int j=0;j<m;j++){
       U s=star[B(j)]&A;int rj=pvdeg[j]+!s;
       if(pdeg[j]+3*PC(s)<lower)return;
       int top=pdeg[j]+3*PC(s);
       FOR(a,s)top-=PC(adj[IX(a)]&s);
       if(top<lower)return;
       r[j]=rj;v[j]=top;
       d0+=max(0,(u-top+1)/2-rj);
    }
    if(d0>restorers+2*penalty)return;
    if(penalty){
       for(int a=0;a<m;a++)for(int b=0;b<a;b++){
           U s=star[B(a)|B(b)];
           if(s&&!(s&~A)){r[a]++;r[b]++;}
       }
       for(int j=0;j<m;j++)restorers-=max(0,(u-v[j]+1)/2-r[j]);
       if(restorers<0)return;
    }
    num[3]++;hist[q][n]++;
    if(finalgoal)screen(A,n,q,v,r);
}
static void walk(U A,U todo,U ge,int n,I V,int e){
    int nr=m-PC(V);
    int q=parentmissing+e+nr;
    if(parentmissing+e>qmax)return;
    if(n+nr>MAXA+qmax-parentmissing-e)return;
    if(duplicate(A))return;
    num[1]++;
    done(A,n,V,nr,q,e);
    if(n==MAXA)return;
    if(n+nr==MAXA+qmax-parentmissing-e && nr>qmax-parentmissing-e){
        U z=0;
        FOR(k,full^V)z|=star[LO(k)];
        todo&=z;
    }
    FOR(k,todo){
        int j=IX(k);U b=LO(k);
        int h=gather(A,adj[j]);
        int d=rm[j][h];
        if(d>3||up[j][h]&A)continue;
        // A step gluing along three ridges creates an interior edge.
        U p=A|b;
        num[0]++;
        walk(p,(todo|(adj[j]&ge))&~p,ge,n+1,V|K[j],e+(d==3));
    }
}
void run2(){
    readParent(); if(parentmissing>qmax)return;
    make(); prepare();
    for(int j=0;j<nf;j++){
       epoch++;
       U b=D(j);
       walk(b,adj[j]&~(2*b-1),~(2*b-1),1,K[j],0);
    }
}
void stats(){
  fprintf(stderr,"nparents=%lld %.2f sec\n",cntin,double(clock())/CLOCKS_PER_SEC);
  for(int i=0;i<24;i++)if(num[i])fprintf(stderr,"%d=%lld ",i,num[i]);
  fputs("\n",stderr);
  for(int q=qmin;q<=qmax;q++){
    fprintf(stderr,"missing %d :",q);
    for(int j=0;j<=MAXA;j++)if(hist[q][j])fprintf(stderr," %d=%lld",j,hist[q][j]);
    fputs("\n",stderr);
  }
  fflush(stderr);fflush(stdout);
}
int go(int argc,char **argv){
  if(argc<4){fprintf(stderr,"qmin qmax goal [number] [start] [step] [M]\n");return 2;}
  M=argc>7?atoi(argv[7]):11;m=M-1;qmin=atoi(argv[1]);qmax=maxmissing=atoi(argv[2]);
  finalgoal=atoi(argv[3]);
  int num=argc>4?atoi(argv[4]):1000000000;
  int start=argc>5?atoi(argv[5]):0;
  int step=argc>6?atoi(argv[6]):1;
  assert(M>=7&&M<=11&&maxmissing>=0&&maxmissing<=8);
  full=B(m)-1;total=B(M)-1;
  rels();
  atlas::index.load("work/atlas");
  for(int q=0;q<=maxmissing;q++){
    int c=5*(M-3)*(M-4)-10*q+4*q+(M>=8?8:10)*q;
    capTable[q]=c/M-2*m+6;
    MAXA=max(MAXA,capTable[q]);
  }
  fprintf(stderr,"m=%d -> M=%d qmin=%d qmax=%d maxpatch=%d target=%d\n",m,M,qmin,qmax,MAXA,finalgoal);
  char line[2048]; int seen=-1;
  while(fgets(line,sizeof(line),stdin)){
    seen++;
    if(seen<start||(seen-start)%step)continue;
    if(cntin>=num)break;
    nf=0;
    for(char *t=strtok(line," \r\t\n");t;t=strtok(NULL," \r\t\n"))K[nf++]=atoi(t);
    if(!nf)continue;
    cntin++;run2();
    if(cntin%1000==0)stats();
  }
  stats();
  for(int j=0;j<128;j++)if(atlas::index.hits[j])fprintf(stderr,"%d:%lld ",j-40,atlas::index.hits[j]); fputs("\n",stderr);
  return 0;
}
}
int main(int argc,char**argv){return sh::go(argc,argv);}
