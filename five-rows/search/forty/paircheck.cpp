/* Check large stable pairs by necessary Gale signs; reads candidate facet lists.
   Each line: number of facets, then bit masks of 5-sets (11 labels).
   No external libraries. C++20 with assertions.
*/
#include <cstdio>
#include "atlas.h"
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
constexpr I V=2047;
U adj[56],allv;
int F[56],nf,goal=40,stops=0;
int mx[11],orient[56];U st[11];
long long tally[24],used;
long long extra[32];
vector<U> stab;
static inline U pickColor(U p){
    U r=0;
    while(p){int x=IX(p);r|=D(x);p&=adj[x];}
    return r;
}
static void independent(U avail,U chosen,int t){
    if(!t){tally[8]++;for(int i=0;i<11;i++)if(PC(chosen&st[i])>mx[i])return;stab.push_back(chosen);return;}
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
static I triple[165],five[462],ntr=0,nf5=0;
static int par(I s,I b){return PC(s&(b-1))%2?-1:1;}
struct GP {int x[6];};
static vector<GP> gp;
static void init(){
    for(I i=0;i<=V;i++){
        if(PC(i)==3)triple[ntr++]=i;
        if(PC(i)==5)five[nf5++]=i;
        if(PC(i)!=2)continue;
        I w=V^i;
        for(I s=w;s;s=(s-1)&w)if(PC(s)==4){
            I y[4];int k=0;
            FOR(b,s)y[k++]=LO(b);
            auto t=[&](int a,int b){return int(i|y[a]|y[b]);};
            gp.push_back({t(0,1),t(2,3),-t(0,2),t(1,3),t(0,3),t(1,2)});
        }
    }
    assert(ntr==165&&nf5==462&&gp.size()==6930);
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
       for(I t:triple){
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
static bool prop(U selected,U left,Signs &s){
    if(left){
       U b=LO(left);
       for(int p: {1,-1}){
          Signs y=s;U stack=b,rem=left^b;
          if(!y.constrain(F[IX(b)],p))continue;
          bool ok=true;
          while(stack){
             int i=IX(stack);stack^=D(i);
             I f=F[i];int pol=0;
             FOR(c,f){
                I a=LO(c);if(y.x[f^a]){pol=y.x[f^a]*par(f,a);break;}
             }
             assert(pol);
             if(!y.constrain(f,pol)){ok=false;break;}
             stack|=adj[i]&rem;
             rem&=~adj[i];
          }
          if(ok&&prop(selected,rem,y))return true;
          if(left==selected)break;
       }
       return false;
    }
    tally[5]++;
    int x;
    do{
       while((x=s.proj(selected))>0){}
       if(x<0)return false;
       tally[6]++;
       x=s.gram();
    }while(x>0);
    if(x<0)return false;
    tally[7]++;
    printf("%d %llu ",nf,(unsigned long long)selected);
    for(int i=0;i<nf;i++)printf("%d ",F[i]);
    for(I i=0;i<2048;i++)if(PC(i)==4)putchar("-?+"[1+s.x[i]]);
    puts("");
    return true;
}
static void run(){
    memset(adj,0,sizeof adj);
    allv=D(nf)-1;
    for(int i=0;i<nf;i++){
       assert(0<F[i]&&F[i]<=V&&PC(I(F[i]))==5);
       for(int j=0;j<i;j++){
          assert(F[j]!=F[i]);
          if(PC(I(F[j]^F[i]))==2){adj[i]|=D(j);adj[j]|=D(i);}
       }
    }
    for(int j=0;j<nf;j++)assert(PC(adj[j])==5);
    if(!atlas::index.check(nf,(unsigned*)F,nf-goal,mx,st))return;
    tally[9]++;
    memset(orient,0,sizeof orient);orient[0]=1;
    U todo=1,rest=allv^1;
    while(todo){
       int i=IX(todo);todo^=D(i);
       FOR(y,adj[i]){
          int j=IX(y);
          int s=-orient[i]*par(F[i],F[i]&~F[j])*par(F[j],F[j]&~F[i]);
          if(orient[j]){if(orient[j]!=s)return;}
          else{orient[j]=s;todo|=D(j);rest^=D(j);}
       }
    }
    if(rest)return;
    stab.clear();
    independent(allv,0,goal/2);
    tally[1]+=stab.size();
    if(stab.size()>used)used=stab.size();
    bool seen=false;
    for(int i=0;i<(int)stab.size();i++)for(int j=0;j<i;j++){
       if(stab[i]&stab[j])continue;
       if(!seen){seen=true;tally[2]++;}
       tally[3]++;
       U u=stab[i]|stab[j];
       Signs s={};
       FOR(x,stab[i])if(!s.constrain(F[IX(x)],orient[IX(x)]))abort();
       FOR(x,stab[j])if(!s.constrain(F[IX(x)],-orient[IX(x)]))abort();
       if(prop(u,0,s)&&stops)return;
    }
}
void stats(){
    fprintf(stderr,"%.2f maxSingle=%lld ",double(clock())/CLOCKS_PER_SEC,used);
    for(int j=0;j<10;j++)fprintf(stderr,"%d=%lld ",j,tally[j]);
    fputs("\n",stderr);fflush(stderr);fflush(stdout);
}
int main(int argc,char**argv){
    if(argc>1)goal=atoi(argv[1]);
    if(argc>2)stops=atoi(argv[2]);
    assert(goal%2==0&&goal>=2);
atlas::index.load("work/atlas");
    init();
    char row[1000];
    while(fgets(row,sizeof row,stdin)){
       char *fp=strtok(row," \n\t\r");if(!fp)continue;
       nf=atoi(fp);assert(nf<=56&&nf>=goal);
       for(int i=0;i<nf;i++){
          char *s=strtok(NULL," \n\t\r");assert(s);F[i]=atoi(s);
       }
       tally[0]++;run();
       if(tally[0]%5000==0)stats();
    }
    stats();return 0;
}
