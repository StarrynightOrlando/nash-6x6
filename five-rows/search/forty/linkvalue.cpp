/* Check large stable pairs by necessary Gale signs; reads candidate facet lists.
   Each line: number of facets, then bit masks of 5-sets (11 labels).
   No external libraries. C++20 with assertions.
*/
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cassert>
#include <cstdint>
#include <bit>
#include <array>
#include <vector>
#include <algorithm>
#include <ctime>
using namespace std;
using U=uint64_t;
using I=unsigned;
#define FOR(i,z) for(auto i=(z);i;i&=(i-1))
#define LO(x) ((x)&(-(x)))
#define IX(x) (int)countr_zero(x)
#define PC(x) (int)popcount(x)
#define B(i) (1u<<(i))
#define D(i) (U(1)<<(i))
static I V=1023;
U adj[56],allv;
int F[56],nf,goal=42,stops=0;
long long tally[24],used;
long long extra[32];
vector<U> stab;
static inline U pickColor(U p){
    U r=0;
    while(p){int x=IX(p);r|=D(x);p&=adj[x];}
    return r;
}
static void independent(U avail,U chosen,int t){
    if(!t){stab.push_back(chosen);return;}
    if(PC(avail)<t)return;
    U r=avail;
    for(int j=1;j<t;j++){
        r^=pickColor(r);
        if(PC(r)<t-j)return;
    }
    FOR(z,r){
       U b=LO(z);avail^=b;
       independent(avail&~adj[IX(z)],chosen|b,t-1);
    }
}
static I triple[45],five[210],ntr=0,nf5=0;
static int par(I s,I b){return PC(s&(b-1))%2?-1:1;}
struct GP {int x[6];};
static vector<GP> gp;
static void init(){
    for(I i=0;i<=V;i++){
        if(PC(i)==2)triple[ntr++]=i;
        if(PC(i)==4)five[nf5++]=i;
        if(PC(i)!=1)continue;
        I w=V^i;
        for(I s=w;s;s=(s-1)&w)if(PC(s)==4){
            I y[4];int k=0;
            FOR(b,s)y[k++]=LO(b);
            auto t=[&](int a,int b){return int(i|y[a]|y[b]);};
            gp.push_back({t(0,1),t(2,3),-t(0,2),t(1,3),t(0,3),t(1,2)});
        }
    }

}
struct Signs {
   int x[2048];
   bool constrain(int f,int p){
       FOR(t,I(f)){
          I a=LO(t);int y=f^a;
          int s=par(f,a)*p;
          if(x[y]==-s)return false;
          x[y]=s;
       }
       return true;
   }
   int proj(U selected){
       bool ch=false;
       for(int ix=0;ix<ntr;ix++){I t=triple[ix];
           I pos=0,neg=0;
           FOR(y,V^t){
              I a=LO(y);int v=x[t|a]*par(t,a);
              if(v>0)pos|=a;
              if(v<0)neg|=a;
           }
           FOR(j,selected){
              int f=F[IX(j)];
              if((f&pos)&&(f&neg))continue;
              I r=f&~(t|pos|neg);
              if(!r)return -1;
              if(r&(r-1))continue;
              if(f&pos){x[t|r]=-par(t,r);neg|=r;}
              else{x[t|r]=par(t,r);pos|=r;}
              ch=true;
           }
       }
       return ch;
   }
   int gram(){
       bool ch=false;
       for(auto &e:gp){
         int pol=0,un=0,h=0,idx=0;
         for(int j=0;j<6;j+=2){
            int a=e.x[j],b=e.x[j+1];
            int u=(a>0?x[a]:-x[-a]),v=x[b];
            if(u*v){
                if(pol&&u*v!=pol){un=2;break;}
                pol=u*v;
            }else{
                un++;
                if(un==2)break;
                if(u){idx=b;h=u;}else{idx=abs(a);h=a<0?-v:v;}
            }
         }
         if(un==0)return -1;
         if(un==1&&h){x[idx]=-pol*h;ch=true;}
       }
       return ch;
   }
};

static int orient[56],Ssign[1024][1024],M;
static void setup(){
    memset(adj,0,sizeof adj);
    memset(orient,0,sizeof orient);
    allv=D(nf)-1;
    orient[0]=1;
    for(int i=0;i<nf;i++){
       assert(0<F[i]&&F[i]<=V&&PC(I(F[i]))==4);
       for(int j=0;j<i;j++){
          assert(F[j]!=F[i]);
          if(PC(I(F[j]^F[i]))==2){adj[i]|=D(j);adj[j]|=D(i);}
       }
    }
    U todo=1,rest=allv^1;
    while(todo){
       int i=IX(todo);todo^=D(i);
       FOR(y,adj[i]){
          int j=IX(y);
          int s=-orient[i]*par(F[i],F[i]&~F[j])*par(F[j],F[j]&~F[i]);
          if(orient[j])assert(orient[j]==s);
          else{orient[j]=s;todo|=D(j);rest^=D(j);}
       }
    }
    assert(rest==0);
    for(int j=0;j<nf;j++)assert(PC(adj[j])==4);
}
static bool good(U x,U y){
    Signs s={};
    FOR(a,x){int i=IX(a);if(!s.constrain(F[i],orient[i]))return false;}
    FOR(a,y){int i=IX(a);if(!s.constrain(F[i],-orient[i]))return false;}
    int t;U z=x|y;tally[2]++;
    do{
        while((t=s.proj(z))>0){}
        if(t<0)return false;
        tally[3]++;
        t=s.gram();
    }while(t>0);
    if(t<0)return false;
    tally[4]++;return true;
}
static int solve(int id){
    setup();
    int upper=(nf/2)*2;
    for(int n=upper;n>=2;n-=2){
       if(nf-n>=12){tally[5]++;return n;}
       stab.clear();
       independent(allv,0,n/2);
       tally[0]+=stab.size();
       for(int i=0;i<(int)stab.size();i++)for(int j=0;j<i;j++)
           if(!(stab[i]&stab[j])){
               tally[1]++;
               if(good(stab[i],stab[j]))return n;
           }
    }
    return 0;
}
static long long totals[36][36];
static void stats(){
    fprintf(stderr,"%.2f tested=%lld ",double(clock())/CLOCKS_PER_SEC,used);
    for(int j=0;j<7;j++)fprintf(stderr,"%d=%lld ",j,tally[j]);
    fputs("\n",stderr);fflush(stderr);fflush(stdout);
}
int main(int argc,char **argv){
    M=atoi(argv[1]);V=B(M)-1;
    int start=argc>2?atoi(argv[2]):0;
    int num=argc>3?atoi(argv[3]):1000000000;
    int step=argc>4?atoi(argv[4]):1;
    init();char row[2048];int id=-1;
    while(fgets(row,sizeof row,stdin)){
       id++;
       if(id<start||(id-start)%step!=0)continue;
       nf=0;
       for(char *s=strtok(row," \n\t\r");s;s=strtok(NULL," \n\t\r"))F[nf++]=atoi(s);
       assert(nf<=35&&nf>=5);
       int k=solve(id);
       printf("%d %d %d\n",id,nf,nf-k);
       totals[nf][nf-k]++;
       used++;if(used%10000==0)stats();
       if(used>=num)break;
    }
    stats();
    for(int i=0;i<=35;i++){
        int n=0;for(int j=0;j<=35;j++)n+=totals[i][j];if(!n)continue;
        fprintf(stderr,"%d : ",i);
        for(int j=0;j<=35;j++)if(totals[i][j])fprintf(stderr,"%d/%lld ",j,totals[i][j]);
        fputs("\n",stderr);
    }
    return 0;
}
