/* Exhaust all label-preserving bistellar moves up to the supplied radius
   starting from a 5-dimensional simplicial polar with 13 vertices.
   No symmetry reduction. Each state is the exact sorted facet list.
   Test whether 74 selected facets are possible, via an induced bipartite
   graph, a balanced coloring and the existence of all triple Radon cuts.
   A surviving selection is NOT necessarily realizable.
   C++20 with __uint128_t, assertions enabled, no external libraries. */
#ifdef NDEBUG
#error Enable assertions
#endif
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cassert>
#include <algorithm>
#include <array>
#include <functional>
#include <unordered_set>
#include <vector>
#include <ctime>
#include <cstring>
using namespace std;
using Mask=__uint128_t;
using U=uint64_t;
using I=unsigned;
using Table=vector<uint16_t>;
struct Hash {
    size_t operator()(const Table& t) const noexcept {
        U v=1;for(auto x:t)v=(v^x)*0x9e3779b97f4a7c15ull;
        return v^(v>>23);
    }
};
static inline int pop(Mask x){return __builtin_popcountll(U(x))+__builtin_popcountll(U(x>>64));}
static inline int ix(Mask x){return U(x)?__builtin_ctzll(U(x)):64+__builtin_ctzll(U(x>>64));}
#define ALL(z,E) for(auto z=(E);z;z&=(z-1))
#define LO(x) ((x)&(-(x)))
#define BIT(i) (Mask(1)<<(i))
constexpr int M=13, goal=74, bound=90;
constexpr I full=(1<<M)-1;
int tlist[286],ntotal;
static unordered_set<Table,Hash> seen;
static long long tot[20],last[20];
static clock_t origin;
static int distNow;
static U stepLimit,steps;
static int limitHit;
static char face[1<<M];
static I trans[1<<M];
static int n;
static int F[bound];
static Mask adj[bound],star[1<<M],avoid[1<<M],all;
static Mask gr[128],cy[286];
static bool built[2];static int ng,ncy;
static bool balanced(Mask s){
    U sums=1;Mask color[2]={},rest=s;
    while(rest){
        Mask component=LO(rest);rest^=component;
        Mask frontier=component;color[0]|=frontier;int side=0;
        while(frontier){
            Mask nb=0;
            ALL(a,frontier)nb|=adj[ix(a)];
            assert(!(nb&color[side]));
            frontier=rest&nb;component|=frontier;
            rest^=frontier;side^=1;color[side]|=frontier;
        }
        int a=pop(component&color[0]),b=pop(component&color[1]);
        sums=(a<64?sums<<a:0)|(b<64?sums<<b:0);
    }
    return !!(sums&(U(1)<<(goal/2)));
}
static Mask odd(Mask s){
    Mask path[bound]={},color[2]={},rest=s;
    while(rest){
        int q[bound],h=0,t=0;
        int a=ix(rest);rest^=BIT(a);
        q[t++]=a;path[a]=BIT(a);color[0]|=BIT(a);
        while(h<t){
            int x=q[h++],c=!!(BIT(x)&color[1]);
            Mask err=adj[x]&color[c];
            if(err){
                int y=ix(err);Mask p=path[x]&path[y];int b=-1;
                ALL(i,p)if(path[ix(i)]==p){b=ix(i);break;}
                assert(b>=0);
                Mask loop=(path[x]^path[y])|BIT(b);assert(pop(loop)%2);
                return loop;
            }
            Mask nw=rest&adj[x];rest^=nw;color[c^1]|=nw;
            ALL(i,nw){int y=ix(i);q[t++]=y;path[y]=path[x]|BIT(y);}
        }
    }
    return 0;
}
static bool cuts(Mask selected){
    if(!built[0]){
        avoid[0]=all;
        for(I x=1;x<=full;x++)avoid[x]=avoid[x&(x-1)]&~star[LO(x)];
        built[0]=true;
    }
    for(int i=0;i<ntotal;i++){
        int t=tlist[i],x=full^t,r=x&(x-1);
        int z=r;
        while(z&&(selected&(avoid[z]|avoid[x^z])))z=(z-1)&r;
        if(!z){
            // Search the shortest witness first in later calls.
            if(i)swap(tlist[i],tlist[i-1]);
            return false;
        }
    }
    return true;
}
static void emit(Mask selected){
    printf("%d %d",distNow,n);
    for(int j=0;j<n;j++)printf(" %d",F[j]);
    ALL(s,selected)printf(" %d",F[ix(s)]);
    puts("");fflush(stdout);
}
static void complete(Mask kept,Mask freepart){
    int need=pop(kept)-goal;
    if(need==0){
        tot[6]++;
        if(!balanced(kept))return;
        tot[7]++;
        if(!cuts(kept))return;
        tot[8]++;emit(kept);return;
    }
    ALL(p,freepart){
        if(pop(p)<need)break;
        complete(kept^LO(p),p&(p-1));
    }
}
static const int comb[7][7]={
 {1},{1,1},{1,2,1},{1,3,3,1},{1,4,6,4,1},{1,5,10,10,5,1},{1,6,15,20,15,6,1}};
static void branch(Mask kept,Mask locked){
    if(limitHit)return;
    ++steps;++tot[3];
    if(stepLimit&&steps>stepLimit){limitHit=1;return;}
    int budget=pop(kept)-goal;
    if(budget<0)return;
    int dem=0,best=999,k=0;Mask br=0,once=0,twice=0;
    for(int j=0;j<ng;j++){
        Mask g=gr[j]&kept;
        int cost=pop(g)-2;
        if(cost<=0)continue;
        Mask freepart=g&~locked;int avail=pop(freepart);
        if(avail<cost||cost>budget)return;
        twice|=freepart&once;once|=freepart;dem+=cost;
        int ways=comb[avail][cost];
        if(ways<best){best=ways;k=cost;br=freepart;}
    }
    if(dem>2*budget||dem>budget+pop(twice))return;
    if(br){
        int single=0;
        for(int j=0;j<ng;j++)single+=max(0,pop(kept&gr[j]&~twice)-2);
        if(dem+single>2*budget)return;
        for(Mask u=br;u;u=(u-1)&br)if(pop(u)==k){
            int high=U(u>>64)?127-__builtin_clzll(U(u>>64)):63-__builtin_clzll(U(u));
            Mask before=BIT(high)-1;
            branch(kept^u,locked|(before&br&~u));
        }
        return;
    }
    tot[4]++;
    Mask pack=0;
    for(int j=0;j<ncy;j++){
        if((cy[j]&kept)!=cy[j])continue;
        Mask c=cy[j]&~locked;
        if(!c)return;
        if(!(pack&c)){pack|=c;if(--budget<0)return;}
        if(!br||pop(c)<pop(br))br=c;
    }
    if(!br){
        Mask cycle=odd(kept);
        if(!cycle){tot[5]++;complete(kept,kept&~locked);return;}
        br=cycle&~locked;
    }
    if(pop(kept)==goal)return;
    ALL(y,br){
        branch(kept^LO(y),locked);
        locked|=LO(y);
    }
}
static int root(int i,int p[]){while(p[i]!=i){p[i]=p[p[i]];i=p[i];}return i;}
static bool pack(int threshold=goal){
    int lastG[bound],p[128],d[128]={};
    memset(lastG,-1,sizeof lastG);
    Mask once=0,twice=0;int dem=0;
    for(int j=0;j<ng;j++){
        p[j]=j;Mask s=gr[j];assert(!(s&twice));
        twice|=s&once;once|=s;dem+=pop(s)-2;
        ALL(x,s){
            int i=ix(x);
            if(lastG[i]>=0)p[root(lastG[i],p)]=root(j,p);
            lastG[i]=j;
        }
    }
    int singles=0;
    for(int j=0;j<ng;j++){
        d[root(j,p)]+=pop(gr[j])-2;
        singles+=max(0,pop(gr[j]&~twice)-2);
    }
    int low=0;
    for(int j=0;j<ng;j++)low+=(d[j]+1)/2;
    return low<=n-threshold&&dem+singles<=2*(n-threshold)&&dem<=n-threshold+pop(twice);
}
static void evaluate(const Table& a,vector<const Table*> *next){
    n=int(a.size());assert(n<=bound&&n%2==0);
    all=BIT(n)-1;ng=ncy=0;
    I ws[bound*8],nws=0;
    memset(face,0,sizeof face);memset(star,0,sizeof star);
    for(int j=0;j<n;j++){
        I f=F[j]=a[j];assert(f<=full&&__builtin_popcount(f)==5);
        for(I s=f;s;s=(s-1)&f){face[s]=1;star[s]|=BIT(j);}
        ALL(b,full^f){
            I w=f|LO(b);
            if(!trans[w])ws[nws++]=w;
            trans[w]|=LO(b);star[w]|=BIT(j);
        }
    }
    for(I i=0;i<nws;i++){
        I w=ws[i],left=trans[w];trans[w]=0;
        int k=__builtin_popcount(left);
        if(k>=3){assert(ng<128);gr[ng++]=star[w];}
        if(!next||k<2||k>4||face[left])continue;
        Table row;
        row.reserve(n+6-2*k);
        // Old simplex list over W is exactly the star to be exchanged.
        for(auto f:a)if((f&w)!=f)row.push_back(f);
        ALL(x,w^left)row.push_back(w^LO(x));
        sort(row.begin(),row.end());
        assert(int(row.size())==n+6-2*k&&row.size()<=bound);
        tot[9]++;
        auto [p,ok]=seen.insert(row);
        if(ok)next->push_back(&*p);
    }
    tot[0]++;
    if(n<goal)return;
    tot[1]++;
    if(!pack())return;
    tot[2]++;
    for(int j=0;j<n;j++){
        adj[j]=0;I f=F[j];
        ALL(b,f){
            Mask t=star[f^LO(b)];
            assert(pop(t)==2);adj[j]|=t^BIT(j);
        }
        assert(pop(adj[j])==5);
    }
    for(int j=0;j<ntotal;j++){
        Mask z=star[tlist[j]];
        if(pop(z)%2){
            ALL(x,z)assert(pop(adj[ix(x)]&z)==2);
            cy[ncy++]=z;
        }
    }
    sort(cy,cy+ncy,[](Mask x,Mask y){return pop(x)<pop(y);});
    built[0]=false;steps=0;limitHit=0;
    branch(all,0);
    if(limitHit){tot[10]++;emit(0);}
}
int main(int argc,char **argv){
    assert(argc>=2);
    int radius=atoi(argv[1]);assert(radius>=0&&radius<=9);
    stepLimit=argc>2?strtoull(argv[2],nullptr,10):0;
    for(int i=1;i<=int(full);i++)if(__builtin_popcount(i)==3)tlist[ntotal++]=i;
    assert(ntotal==286);
    int v;Table start;
    while(scanf("%d",&v)==1)start.push_back(v);
    sort(start.begin(),start.end());assert(start.size()==90);
    assert(adjacent_find(start.begin(),start.end())==start.end());
    vector<const Table*> layer{&*seen.insert(start).first};
    origin=clock();
    for(distNow=0;distNow<=radius;distNow++){
        auto cur=std::move(layer);layer.clear();
        memset(tot,0,sizeof tot);
        for(auto t:cur)evaluate(*t,distNow<radius?&layer:nullptr);
        fprintf(stderr,"distance %d",distNow);
        for(int z=0;z<=10;z++){fprintf(stderr," %d=%lld",z,tot[z]);last[z]+=tot[z];}
        fprintf(stderr," next %zu clock %.3f\n",layer.size(),(double)(clock()-origin)/CLOCKS_PER_SEC);
        fflush(stderr);
    }
    fprintf(stderr,"total %zu survived %lld limit %lld\n",seen.size(),last[8],last[10]);
    return last[10]?2:(last[8]?1:0);
}
