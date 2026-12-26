/* Exploratory (without a cap: exhaustive) signed defect incidence search, m=13.
   General trial for larger missing-facet budgets. Each of u missing facets has either 4 active majority
   labels, or 3 majority labels + 2 minority labels. Row signs are normalized
   as specified by their multiplicities. Only necessary conditions. */
#ifdef NDEBUG
#error Enable assertions
#endif
#include <algorithm>
#include <bit>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <ctime>
#include <cstdint>
#include <cassert>
using namespace std;
using I=unsigned;
using Z=long long;
constexpr int MAX=14,MAXV=20;
struct Column {
    I active,minor,major,key,desc,equal;
    int weight;
};
static vector<Column> values;
static int u,p,m,holes;
static I whole,four,positiveRows,same;
static int sumv[1<<MAX];
static int needM[MAX],needN[MAX];
static int overlap[MAX][MAX];
static vector<int> pool[24];
static int selected[24];
static Z states[24],hit,cap,budget;
static int limOut;
static inline int pc(I x){return popcount(x);}
static inline I b(int i){return I(1)<<i;}
static inline int ix(I x){return countr_zero(x);}
#define EACH(x,A) for(I x=(A);x;x&=(x-1))
static bool allowed(const Column& a,const Column& c){
    // No two ordinary light labels have the same three-row support, q=0.
    if(!holes&&a.active==c.active&&(a.weight==3||a.minor==c.minor))return false;
    I shared=a.active&c.active;
    I pos=shared&(four|(a.minor^c.minor)),neg=shared&~(four|a.minor|c.minor);
    return sumv[pos]==sumv[neg];
}
static bool finish(int dep){
    if(hit++<limOut){
        printf("u %d p %d",u,p);
        for(int i=0;i<dep;i++){
            const auto &h=values[selected[i]];
            printf(" %u,%u",h.active,h.minor);
        }
        puts("");fflush(stdout);
    }
    return cap>0&&hit>=cap;
}
static bool search(int dep,int total,I tie,int cost,int lowcount){
    states[dep]++;
    if(budget&&--budget==0)return true;
    if(dep==m){assert(!total);return finish(dep);}
    const int left=m-dep;
    const int minw=dep?values[selected[dep-1]].weight:(holes?0:3);
    if(total<minw*left)return false;
    I neverA=0,neverB=0,must=0;
    for(int j=0;j<u;j++){
        if(needM[j]+needN[j]>left)return false;
        if(!needM[j])neverA|=b(j);
        if(!needN[j])neverB|=b(j);
        if(needM[j]+needN[j]==left)must|=b(j);
    }
    const auto &src=pool[dep];auto &dst=pool[dep+1];
    size_t i=0;
    for(int k:src){
        const auto &x=values[k];
        if(x.weight*left>total)break;
        size_t start=i++;
        if((x.desc&tie)||(must&~x.active)||(x.major&neverA)||(x.minor&neverB))continue;
        int extra=(x.weight<3);
        if(holes&&x.weight==3){
            for(int j=0;j<dep;j++)if(values[selected[j]].active==x.active)extra=1;
        }
        int newlow=lowcount+(x.weight<3);
        if(holes==1&&(m%2)&&newlow>1)continue;
        if(cost+extra>4*holes)continue;
        if(cost+extra+newlow>(holes<=3&&(m%2)?5*holes:5*holes+2*holes/3))continue;
        bool good=true;
        EACH(z,x.active)EACH(t,z&(z-1)){
            int a=ix(z),c=ix(t);
            if(overlap[a][c]>=4)good=false;
            if(overlap[a][c]==3){
                int sa=!!(x.minor&b(a)),sc=!!(x.minor&b(c));
                for(int l=0;l<dep;l++){
                    const auto &h=values[selected[l]];
                    if((h.active&b(a))&&(h.active&b(c))){
                        sa+=!!(h.minor&b(a));sc+=!!(h.minor&b(c));
                    }
                }
                int ai=(four&b(a))?-1:(sa==2?1:-1);
                int ci=(four&b(c))?-1:(sc==2?1:-1);
                if(ai*sumv[b(a)]==ci*sumv[b(c)])good=false;
            }
        }
        if(!good)continue;
        // A 4-set (ridge) cannot belong to three distinct missing facets.
        if(dep>=3)for(int a=2;a<dep&&good;a++){
            I h=x.active&values[selected[a]].active;if(pc(h)<3)continue;
            for(int j=1;j<a&&good;j++){
                I r=h&values[selected[j]].active;if(pc(r)<3)continue;
                for(int l=0;l<j;l++)if(pc(r&values[selected[l]].active)>=3){good=false;break;}
            }
        }
        if(!good)continue;
        EACH(q,x.major)needM[ix(q)]--;
        EACH(q,x.minor)needN[ix(q)]--;
        EACH(q,x.active)EACH(r,q&(q-1))overlap[ix(q)][ix(r)]++;
        selected[dep]=k;
        if(left>1){
            dst.clear();
            I na=neverA,nb=neverB,forced=0;
            for(int j=0;j<u;j++){
                if(!needM[j])na|=b(j);
                if(!needN[j])nb|=b(j);
                if(needM[j]+needN[j]==left-1)forced|=b(j);
            }
            I coverA=0,coverB=0;
            int maxw=total-x.weight-(left-2)*x.weight;
            for(size_t j=start;j<src.size();j++){
                const auto &c=values[src[j]];
                if(c.weight>maxw)break;
                if((c.major&na)||(c.minor&nb)||(forced&~c.active)||!allowed(x,c))continue;
                dst.push_back(src[j]);coverA|=c.major;coverB|=c.minor;
            }
            if((coverA|na)!=whole||(coverB|nb)!=whole)good=false;
        }
        if(good&&search(dep+1,total-x.weight,tie&x.equal,cost+extra,newlow))return true;
        EACH(q,x.major)needM[ix(q)]++;
        EACH(q,x.minor)needN[ix(q)]++;
        EACH(q,x.active)EACH(r,q&(q-1))overlap[ix(q)][ix(r)]--;
    }
    return false;
}
int main(int argc,char **argv){
    if(argc<3)return 2;
    u=atoi(argv[1]);p=atoi(argv[2]);m=argc>6?atoi(argv[6]):13;
    int D=argc>7?atoi(argv[7]):12;
    holes=(D-u)/2;
    assert(m>=13&&m<=20&&holes>=0&&holes<m/3.0&&!(D&1));
    cap=argc>3?atoll(argv[3]):0;budget=argc>4?atoll(argv[4]):0;
    limOut=argc>5?atoi(argv[5]):10;
    assert(u<=MAX&&p<=u&&p>=0&&!(u%2)&&!(p%2));
    whole=b(u)-1;four=b(p)-1;positiveRows=(b(p/2)-1)|((b((u-p)/2)-1)<<p);
    for(int i=0;i<u;i++){
        needM[i]=i<p?4:3;needN[i]=i<p?0:2;
        if(i+1<u&&(!(four&b(i))==!(four&b(i+1)))&&(!(positiveRows&b(i))==!(positiveRows&b(i+1))))same|=b(i);
    }
    for(I i=0;i<=whole;i++)sumv[i]=pc(i&positiveRows)-pc(i&~positiveRows);
    for(I a=0;a<=whole;a++){
        if(!holes&&(pc(a)<3||pc(a)>5*u-p-3*(m-1)))continue;
        if(pc(a)==1)continue;
        I r=a&~four;
        for(I low=r;;low=(low-1)&r){
            if(!sumv[low|(a&four)]&&(pc(a)!=2||pc(low|(a&four))==2)){
                Column t={a,low,a^low,0,0,0,pc(a)};
                int prev=-1;
                for(int j=0;j<u;j++){
                    int d=!!(a&b(j))+!!(low&b(j));
                    t.key=t.key*3+d;
                    if(prev==d)t.equal|=b(j-1);
                    if(prev>d)t.desc|=b(j-1);
                    prev=d;
                }
                values.push_back(t);
            }
            if(!low)break;
        }
    }
    sort(values.begin(),values.end(),[](auto a,auto c){return a.weight<c.weight||(a.weight==c.weight&&a.key<c.key);});
    for(int i=0;i<int(values.size());i++)pool[0].push_back(i);
    bool partial=search(0,5*u-p,same,0,0);
    fprintf(stderr,"%s u %d p %d types %zu hits %lld counts",partial?"partial":"complete",u,p,values.size(),hit);
    for(int k=0;k<=m;k++)fprintf(stderr," %lld",states[k]);
    fprintf(stderr," time %.2f sec\n",(double)clock()/CLOCKS_PER_SEC);
    return partial?2:(hit?1:0);
}
