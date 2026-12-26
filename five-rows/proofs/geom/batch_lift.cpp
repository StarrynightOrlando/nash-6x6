/* A 40-set support filter for the 6 x 6 extension problem, C++20.
   Each input line contains the 40 five-label sets as positive decimal bit masks.
   Also accepts paircheck output: #facets, selected-mask, facet list, optional signs.
   The proof uses ONLY the 40 sets. See support_lift.md and batch_lift.md.
   stderr: statistics. stdout: only cases needing further work, one per line.
   --all: one diagnostic per input. --proof PATH: write group certificates.
   --coherent: extra sign checks for forced Gale circuits in subbranches.
   --max40: explicitly assume E(5,6)<=40 (including the artificial pair).
   No solver, external catalogue, floating point, hashing, or random deletion.
*/
#ifdef NDEBUG
#error Run with assertions enabled
#endif
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <ctime>
#include <vector>
#ifdef _WIN32
extern "C" __declspec(dllimport) void* __stdcall GetCurrentProcess(void);
extern "C" __declspec(dllimport) int __stdcall SetPriorityClass(void*,unsigned long);
#endif
using namespace std;
using U=uint64_t;
using I=unsigned;
using S=int8_t;
static constexpr int H=2048, V=H-1, M=924, words=(M+63)/64;
static inline int pc(I x){return popcount(x);}
static inline I lo(I x){return x&-x;}
static inline int parity(I set,I elem){return (pc(set&(elem-1))&1)?-1:1;}
#define EACH(r,x) for(I r=(x);r;r&=r-1)
static vector<I> fives,sixes,sevens,triples;
static int ti[H];
struct Relation {uint16_t p[6];};
static vector<Relation> gp;
static void init(){
    for(I i=0;i<H;++i){
        switch(pc(i)){
            case 3:ti[i]=int(triples.size());triples.push_back(i);break;
            case 5:fives.push_back(i);break;
            case 6:sixes.push_back(i);break;
            case 7:sevens.push_back(i);break;
            case 4:
                for(I t=V^i;t;t=(t-1)&(V^i))if(pc(t)==4){
                    I x[4];int k=0;
                    EACH(p,t)x[k++]=lo(p);
                    auto d=[&](int a,int b){return uint16_t(i|x[a]|x[b]);};
                    gp.push_back(Relation{{d(0,1),d(2,3),d(0,2),d(1,3),d(0,3),d(1,2)}});
                }
        }
    }
    assert(triples.size()==165&&fives.size()==462&&sixes.size()==462&&sevens.size()==330&&gp.size()==11550);
}
static I anchor[40];
static int cutoff=37; // --tight instead proves at most 35 uncharged exterior states.
static bool inside[H],contains[H],inS[H];
static S K[H];
// A deterministic rank-six closure. Failure rules out this anchor.
static bool kclosure(){
    memset(K,0,sizeof K);
    // Fix only ONE arbitrary global sign. When the smallest facet is
    // isolated, seed a nontrivial component if there is one.
    I root=anchor[0];
    for(I f:anchor){
        if(any_of(anchor,anchor+40,[&](I g){return pc(f&g)==4;})){
            root=f;break;
        }
    }
    K[root|lo(V^root)]=1;
    bool change;
    do{
        change=false;
        for(I f:anchor){
            int s=0;bool free=false;
            EACH(j,V^f){
                I b=lo(j);int z=parity(f,b)*K[f|b];
                if(!z)free=true;
                else if(!s)s=z;
                else if(s!=z)return false;
            }
            if(s&&free){
                EACH(j,V^f){I b=lo(j);K[f|b]=S(s*parity(f,b));}
                change=true;
            }
        }
        // Every signed part of a circuit must escape every known face.
        for(I w:sevens){
            I p=0,m=0,r=0;
            EACH(i,w){
                I b=lo(i);int v=parity(w,b)*K[w^b];
                if(v>0)p|=b;else if(v<0)m|=b;else r|=b;
            }
            if(inside[p|r]||inside[m|r])return false;
            EACH(i,r){
                I b=lo(i);
                bool positive=inside[(p|r)^b],negative=inside[(m|r)^b];
                if(positive&&negative)return false;
                if(positive||negative){
                    K[w^b]=S((positive?1:-1)*parity(w,b));change=true;
                }
            }
        }
        // Products have signs +,-,+. After sorting, all three acquire
        // the same common permutation factor.
        for(const auto& e:gp){
            auto a=e.p;
            int x=K[a[0]]*K[a[1]],y=-K[a[2]]*K[a[3]],z=K[a[4]]*K[a[5]];
            int h=x+y+z;
            if(h==3||h==-3)return false;
            if(h!=2&&h!=-2)continue;
            int j=!x?0:!y?2:4;
            int u=a[j],v=a[j+1],sg=(j==2?1:-1)*(h/2);
            if(K[u]){K[v]=S(sg*K[u]);change=true;}
            else if(K[v]){K[u]=S(sg*K[v]);change=true;}
        }
    }while(change);
    return true;
}
// Rank-four Gale signs. For a fixed 3-set T, each support F must see
// both signs on F minus T. Force the last sign whenever necessary.
struct Gale {
    S g[H];
    I pos[165],neg[165];
    U todo[3];
    void notify(int j){todo[j>>6]|=U(1)<<(j&63);}
    bool put(I y,int sg){
        if(g[y])return g[y]==sg;
        g[y]=S(sg);
        EACH(t,y){
            I a=lo(t);int j=ti[y^a];
            if(parity(y,a)*sg>0)pos[j]|=a;else neg[j]|=a;
            notify(j);
        }
        return true;
    }
    bool nonmono(I extra=0){
        auto bad=[&](I m){return contains[m]||(extra&&(extra&m)==extra);};
        while(todo[0]|todo[1]|todo[2]){
            int k=todo[0]?0:todo[1]?1:2;
            int j=64*k+countr_zero(todo[k]);todo[k]&=todo[k]-1;
            I t=triples[j],p=t|pos[j],m=t|neg[j];
            if(bad(p)||bad(m))return false;
            EACH(x,V^(p|m)){
                I a=lo(x);
                bool down=bad(p|a),up=bad(m|a);
                if(up&&down)return false;
                if((up||down)&&!put(t|a,(up?1:-1)*parity(t,a)))return false;
            }
        }
        return true;
    }
    bool test(I f,int orient)const {
        Gale z=*this;
        EACH(x,f){
            I a=lo(x);
            if(!z.put(f^a,orient*parity(f,a)))return false;
        }
        // All new constraints for f are needed, even for triples untouched
        // by the new signs.
        z.todo[0]=z.todo[1]=~U(0);z.todo[2]=(U(1)<<37)-1;
        return z.nonmono(f);
    }
};
static bool P[H],forced[H];
static bool gclosure(){
    Gale b={};
    b.put(anchor[0]^lo(anchor[0]),1); // independent global orientation
    b.todo[0]=b.todo[1]=~U(0);b.todo[2]=(U(1)<<37)-1;
    if(!b.nonmono())return false;
    memset(P,0,sizeof P);memset(forced,0,sizeof forced);
    for(I f:fives){
        int q=0;bool free=false,bad=false;
        EACH(x,f){
            I a=lo(x);int v=parity(f,a)*b.g[f^a];
            if(!v)free=true;
            else if(!q)q=v;
            else if(q!=v){bad=true;break;}
        }
        if(bad)continue;
        if(!free){P[f]=forced[f]=true;continue;}
        P[f]=(q>=0&&b.test(f,1))||(q<=0&&b.test(f,-1));
        if(inS[f]){
            if(!P[f])return false;
            forced[f]=true;
        }
    }
    for(I f:anchor)if(!forced[f])return false;
    return true;
}
static bool tighten(bool *P,bool *forced){
    bool change;
    do{
        change=false;
        for(I y:sixes){
            int n=0,r=0;
            EACH(x,y){I f=y^lo(x);n+=P[f];r+=forced[f];}
            if(r>2||(r==1&&n<2))return false;
            if(n==1||(r==2&&n>2)){
                EACH(x,y){I f=y^lo(x);if(P[f]&&!forced[f]){P[f]=false;change=true;}}
            }
            if(n==2&&r==1){
                EACH(x,y){I f=y^lo(x);if(P[f]&&!forced[f]){forced[f]=true;change=true;}}
            }
        }
    }while(change);
    return true;
}


static int nw;
struct Mask {
    U a[words];
    void set(int j){a[j>>6]|=U(1)<<(j&63);}
    void clear(int j){a[j>>6]&=~(U(1)<<(j&63));}
    bool test(int j)const{return (a[j>>6]>>(j&63))&1;}
    int first()const{
        for(int i=0;i<nw;++i)if(a[i])return 64*i+countr_zero(a[i]);
        return -1;
    }
    int size()const{int s=0;for(int i=0;i<nw;++i)s+=popcount(a[i]);return s;}
    void unite(const Mask& t){for(int i=0;i<nw;++i)a[i]|=t.a[i];}
    void cut(const Mask& t){for(int i=0;i<nw;++i)a[i]&=t.a[i];}
    void minus(const Mask& t){for(int i=0;i<nw;++i)a[i]&=~t.a[i];}
};
static int nodes,bonus;
static int YY[M],state[H][2],cls[M];
static Mask adjacent[M],members[H],all;
static void addbipartite(Mask p,Mask m){
    for(int h=0;h<nw;++h){
        assert(!(p.a[h]&m.a[h]));
        for(U t=p.a[h];t;t&=t-1)adjacent[64*h+countr_zero(t)].unite(m);
        for(U t=m.a[h];t;t&=t-1)adjacent[64*h+countr_zero(t)].unite(p);
    }
}
static void build(){
    nodes=0;bonus=0;
    memset(state,-1,sizeof state);memset(members,0,sizeof members);
    memset(adjacent,0,sizeof adjacent);all={};
    for(I f:fives)if(P[f]&&!inS[f]){
        int p=0,m=0;
        EACH(t,V^f){
            I a=lo(t);int s=parity(f,a)*K[f|a];p|=s>0;m|=s<0;
        }
        if(!p||!m)bonus++;
    }
    for(I y:sixes){
        int a=0,b=0;
        EACH(i,y){I f=y^lo(i);a+=P[f];b+=inS[f];}
        if(a<2||b>=2)continue;
        for(int s:{-1,1})if(!K[y]||K[y]==s){
            int j=nodes++;assert(j<M);
            all.set(j);YY[j]=int(y)*s;state[y][s>0]=j;
            for(I t=y;t;t=(t-1)&y)members[t].set(j);
            members[0].set(j);
        }
        if(!K[y]){
            adjacent[nodes-1].set(nodes-2);adjacent[nodes-2].set(nodes-1);
        }
    }
    nw=(nodes+63)>>6;
    for(I w:sevens){
        I p=0,m=0,u=0;
        EACH(t,w){
            I a=lo(t);int h=parity(w,a)*K[w^a];
            if(h>0)p|=a;else if(h<0)m|=a;else u|=a;
        }
        Mask A=members[p|u],B=members[m|u];
        EACH(t,u){
            I a=lo(t);auto y=state[w^a];int j=parity(w,a)>0;
            if(y[1-j]>=0)A.set(y[1-j]); // cofactor negative at omitted a
            if(y[j]>=0)B.set(y[j]);
        }
        addbipartite(A,B);
    }
}
static I mix(I x){
    x^=x>>16;x*=0x7feb352du;x^=x>>15;x*=0x846ca68bu;x^=x>>16;return x;
}
static int greedy(Mask live,int lim,int mode){
    U used[M]={};int deg[M];I tie[M];
    if(lim<=0)return live.size()?1:0;
    for(int i=0;i<nodes;++i){
        cls[i]=-1;Mask temp=adjacent[i];temp.cut(live);deg[i]=temp.size();
        tie[i]=(mode<2?I(nodes-i):mix(I(i+1009*mode)));
    }
    int top=0;
    while(live.first()>=0){
        int pick=-1,best=-1;
        for(int h=0;h<nw;++h)for(U p=live.a[h];p;p&=p-1){
            int i=64*h+countr_zero(p);
            int s=1024*(1+popcount(used[i]))-deg[i];
            if(s>best||(s==best&&tie[i]>tie[pick])){best=s;pick=i;}
        }
        assert(pick>=0);
        int c=countr_one(used[pick]);
        if(c>=lim)return c+1;
        cls[pick]=c;top=max(top,c+1);live.clear(pick);
        for(int h=0;h<nw;++h)for(U p=live.a[h];p;p&=p-1){
            int i=64*h+countr_zero(p);
            if(!adjacent[pick].test(i))used[i]|=U(1)<<c;
            else if(mode&1)deg[i]--;
        }
    }
    for(int i=0;i<nodes;++i)if(cls[i]>=0)for(int j=0;j<i;++j)
        if(cls[i]==cls[j])assert(adjacent[i].test(j));
    return top;
}
static U visits=0,maxvisit=200000;
static int witness[M];
// Decide if an independent set of at least t vertices remains.
// 0 no, 1 witness, 2 resource limit (unresolved).
static int search(Mask p,int t){
    if(!t)return 1;
    if(++visits>maxvisit)return 2;
    if(p.size()<t)return 0;
    Mask rest=p;
    for(int i=1;i<t;++i){
        Mask h=rest;
        for(int v=h.first();v>=0;v=h.first()){
            rest.clear(v);h.cut(adjacent[v]);
        }
        if(rest.size()<t-i)return 0;
    }
    for(int v=rest.first();v>=0;v=rest.first()){
        p.clear(v);rest.clear(v);
        Mask q=p;q.minus(adjacent[v]);
        witness[t-1]=v;
        int b=search(q,t-1);
        if(b)return b;
    }
    return 0;
}
struct Domain {
    bool p[H],h[H];
};
static Domain dom[463];
static FILE *proof=nullptr;
static bool max40=false,check_coherent=false;
static U numSplit,numCover,numExact;
static int maxraw;
static char glyph(int c){return c<0?'.':c<26?char('A'+c):char('a'+c-26);}
static bool nonface(I f){
    int p=0,m=0;
    EACH(t,V^f){
        I a=lo(t);int s=parity(f,a)*K[f|a];p|=s>0;m|=s<0;
    }
    return p&&m;
}
// Return zero on certification, 1 if a relaxation survives and 2 at a limit.
static bool coherent(const bool *h){
    // For every required positive five-set there is a scalar sign q_f
    // such that sign[f-a]=(-1)^rank(a) q_f. Each component may be
    // normalized separately for this equality test only.
    S sign[H]={},q[H]={};
    for(I root:fives)if(h[root]&&!q[root]){
        q[root]=1;
        bool change=true;
        while(change){
            change=false;
            for(I f:fives)if(h[f]){
                int v=q[f];bool free=false;
                EACH(i,f){
                    I a=lo(i);int x=parity(f,a)*sign[f^a];
                    if(!x)free=true;
                    else if(!v)v=x;
                    else if(v!=x)return false;
                }
                if(v){
                    q[f]=S(v);
                    if(free){
                        EACH(i,f){I a=lo(i);sign[f^a]=S(parity(f,a)*v);}
                        change=true;
                    }
                }
            }
        }
    }
    return true;
}
static int partition(int dep){
    if(numSplit>=20000)return 2;
    Domain &z=dom[dep];
    if(!tighten(z.p,z.h)){if(proof)fprintf(proof,"x\n");return 0;}
    if(check_coherent&&dep&&!coherent(z.h)){if(proof)fprintf(proof,"gq\n");return 0;}
    int b=0;
    Mask live={};
    for(I f:fives)if(z.p[f]&&!inS[f]){
        live.unite(members[f]);
        if(!nonface(f))b++;
    }
    if(max40)b=0; // the 40 anchors already exhaust the projected pairs
    int lim=cutoff-b;
    for(int j=0;j<4;++j){
        int k=greedy(live,lim,j);
        if(k<=lim){
            numCover++;maxraw=max(maxraw,40+b+k);
            if(proof){
                fprintf(proof,"c ");
                for(int i=0;i<nodes;++i)fputc(glyph(cls[i]),proof);
                fputc('\n',proof);
            }
            return 0;
        }
    }
    int win=-1;I pivot=0;
    for(I f:fives)if(z.p[f]&&!z.h[f]){
        int score=members[f].size()+100*(!nonface(f));
        if(score>win){win=score;pivot=f;}
    }
    if(pivot){
        assert(dep<462);
        if(proof)fprintf(proof,"s %u\n",pivot);
        numSplit++;
        dom[dep+1]=z;dom[dep+1].p[pivot]=false;
        int a=partition(dep+1);
        if(a)return a;
        dom[dep+1]=z;dom[dep+1].h[pivot]=true;
        return partition(dep+1);
    }
    if(lim<0)return 1;
    int a=search(live,lim+1);
    if(!a){numExact++;maxraw=max(maxraw,40+cutoff);if(proof)fprintf(proof,"d\n");}
    return a;
}
static bool readrow(char *line){
    U a[64];int n=0;
    for(char *p=strtok(line," \r\n\t");p;p=strtok(nullptr," \r\n\t")){
        if(*p=='+'||*p=='-'||*p=='?')break;
        char *end=nullptr;U x=strtoull(p,&end,10);
        assert(end!=p&&!*end&&n<64);
        a[n++]=x;
    }
    if(!n)return false;
    if(n==40){
        for(int i=0;i<40;++i){assert(a[i]<H);anchor[i]=I(a[i]);}
    }else{
        assert(a[0]>=40&&a[0]<=56&&a[0]+2==U(n)&&popcount(a[1])==40&&!(a[1]>>a[0]));
        int k=0;
        for(int i=0;i<int(a[0]);++i)if((a[1]>>i)&1){assert(a[2+i]<H);anchor[k++]=I(a[2+i]);}
        assert(k==40);
    }
    sort(anchor,anchor+40);
    memset(inside,0,sizeof inside);memset(contains,0,sizeof contains);memset(inS,0,sizeof inS);
    inside[0]=true;
    for(I f:anchor){
        assert(f<H&&pc(f)==5&&!inS[f]);inS[f]=true;
        for(I t=f;t;t=(t-1)&f)inside[t]=true;
        contains[f]=true;
        for(I t=V^f;t;t=(t-1)&(V^f))contains[f|t]=true;
    }
    return true;
}
static int cnt(S *x,const vector<I>& A){int s=0;for(I i:A)s+=x[i]!=0;return s;}
static int cnt(bool *x,const vector<I>& A){int s=0;for(I i:A)s+=x[i];return s;}
int main(int argc,char **argv){
#ifdef _WIN32
    SetPriorityClass(GetCurrentProcess(),0x4000); // below normal
#endif
    init();
    bool diagnostic=false;
    for(int i=1;i<argc;++i){
        if(!strcmp(argv[i],"--all"))diagnostic=true;
        else if(!strcmp(argv[i],"--max40"))max40=true;
        else if(!strcmp(argv[i],"--tight"))cutoff=35;
        else if(!strcmp(argv[i],"--coherent"))check_coherent=true;
        else if(!strcmp(argv[i],"--proof")&&i+1<argc){proof=fopen(argv[++i],"w");assert(proof);}
        else if(!strcmp(argv[i],"--limit")&&i+1<argc)maxvisit=strtoull(argv[++i],nullptr,10);
        else{fprintf(stderr,"usage: batch_lift [--all] [--proof file] [--limit dfs_calls] [--max40] [--coherent] [--tight]\n");return 2;}
    }
    if(cutoff==35&&!max40){fprintf(stderr,"--tight requires --max40\n");return 2;}
    if(max40){
        fprintf(stderr,"CONDITIONAL: assuming E(5,6)<=40, including artificial pair; b=0.\n");
        if(proof)fprintf(proof,"! assume-E5x6-at-most-40\n");
        if(cutoff==35&&proof)fprintf(proof,"! exterior-at-most-35\n");
    }
    char line[8192];
    U total=0,stats[8]={},steps=0;
    while(fgets(line,sizeof line,stdin)){
        assert(strlen(line)<sizeof(line)-1);
        if(!readrow(line))continue;
        total++;
        nodes=bonus=0;visits=0;numSplit=numCover=numExact=0;maxraw=0;
        int k=0,g=0,h=0;
        bool full=true;
        EACH(t,V)if(!inside[lo(t)])full=false;
        if(proof)fprintf(proof,"@ %llu\n",(unsigned long long)total);
        int code=0;
        if(!full)code=7;
        else if(!kclosure()){
            code=1;if(proof)fprintf(proof,"k\n");
        }else if(!gclosure()||!tighten(P,forced)){
            code=2;if(proof)fprintf(proof,"g\n");
        }else{
            k=cnt(K,sixes);g=cnt(P,fives);h=cnt(forced,fives);
            build();
            memcpy(dom[0].p,P,sizeof P);memcpy(dom[0].h,forced,sizeof forced);
            int z=partition(0);
            code=z==0?(numExact?4:3):z==1?5:6;
        }
        stats[code]++;steps+=visits;
        if(proof&&code>=5)fprintf(proof,"unresolved %d\n",code);
        if(diagnostic)printf("%llu %d %d %d %d %d %d %d %llu %llu %llu %llu\n",
            (unsigned long long)total,code,k,g,h,nodes,bonus,maxraw,(unsigned long long)numSplit,
            (unsigned long long)numCover,(unsigned long long)numExact,(unsigned long long)visits);
        else if(code>=5){for(int i=0;i<40;++i)printf("%u%c",anchor[i],i==39?'\n':' ');}
        if(!(total%10000))fprintf(stderr,"cases=%llu unresolved=%llu elapsed=%.2f\n",(unsigned long long)total,(unsigned long long)(stats[5]+stats[6]+stats[7]),double(clock())/CLOCKS_PER_SEC);
    }
    if(proof)fclose(proof);
    fprintf(stderr,"total=%llu k-impossible=%llu g-impossible=%llu cover=%llu exact=%llu stable-remains=%llu timeout=%llu absent=%llu dfs=%llu seconds=%.3f\n",
         (unsigned long long)total,(unsigned long long)stats[1],(unsigned long long)stats[2],(unsigned long long)stats[3],(unsigned long long)stats[4],
         (unsigned long long)stats[5],(unsigned long long)stats[6],(unsigned long long)stats[7],(unsigned long long)steps,double(clock())/CLOCKS_PER_SEC);
    return stats[5]+stats[6]+stats[7]?1:0;
}

