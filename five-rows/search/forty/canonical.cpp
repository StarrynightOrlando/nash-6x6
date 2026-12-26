/* Generate an over-cover of eligible simplicial 5-set isomorphism classes.
   Parent M-1 -> M vertices. Each facet is a bit set with five set bits.
   Never use an assumption of realizability for a table produced.
   This program avoids any external catalogues.
*/
#include <cstdio>
#include <cstdlib>
#include <cassert>
#include <cstdint>
#include <cstring>
#include <array>
#include <algorithm>
#include <tuple>
#include <string>
#include <vector>
#include <unordered_set>
#include <ctime>
#include <bit>
using namespace std;
using U=uint64_t;
using I=unsigned;
#define FOR(i,z) for(auto i=(z);i;i&=(i-1))
#define LO(x) ((x)&(-(x)))
#define IX(x) (int)countr_zero(x)
#define PC(x) (int)popcount(x)
#define B(i) (1u<<(i))
#define D(i) (U(1)<<(i))
template<class T> bool one(T z){return !(z&(z-1));}
static constexpr int H=2048;
long long nums[32],freq[20][20],tally[20];
int maxmissing,M,m,MAXA,nbasis,upper,lower;
I total,full;
int nf;I K[56],F[56]; // K parent, F extended
I subsets[H][10],label[H][5],id5[H],by5[512];
int mark[H];
U adj[56],star[H];
I excl[56][56];
int parentmissing,nev,pdeg[12],pvdeg[12];
U pairs[56]; int pn=0;
long long cntin=0;
struct Key {
    array<U,8> f;
    bool operator==(const Key& k) const {return f==k.f;}
    bool operator<(const Key& k) const{return f<k.f;}
};
struct KeyHash {
    size_t operator()(const Key& k) const {
        U v=1;
        for(auto x:k.f){v=(v^x)*0x9e3779b97f4a7c15ull;v^=v>>32;}
        return v;
    }
};
unordered_set<Key,KeyHash> pool;
void show(const Key& K){
    for(int i=0;i<8;i++) FOR(j,K.f[i]) printf("%u ",by5[i*64+IX(j)]);
    puts("");
}
struct Canon {
    U val[12],tr[12],twin[12];
    int N,w[12][12];
    I perm[12],ne[12],fv[56],bp[12];
    Key best;
    bool first;
    void rec(int dep,I left){
        if(!left){
            Key ans={};
            for(int j=0;j<N;j++){
                I z=0;
                FOR(a,fv[j]) z|=perm[IX(a)];
                int h=id5[z];
                ans.f[h/64]|=D(h%64);
            }
            if(first||ans<best){best=ans;first=false;memcpy(bp,perm,sizeof perm);}
            return;
        }
        I sel=0; U v=~U(0),b=0;
        FOR(k,left){
            int p=IX(k);
            if(val[p]<v ||(val[p]==v&&tr[p]>b)){sel=0;v=val[p];b=tr[p];}
            if(val[p]==v && tr[p]==b)sel|=LO(k);
        }
        while(sel){
            int x=IX(sel);
            perm[x]=B(dep);
            I rest=left^B(x);
            FOR(k,rest){int j=IX(k);tr[j]=tr[j]*32+w[x][j];}
            rec(dep+1,rest);
            FOR(k,rest)tr[IX(k)]>>=5;
            sel&=~twin[x];
}
}
    Key get(int n,I *fa){
        N=n; first=true;
        memset(w,0,sizeof w);
        memset(tr,0,sizeof tr);
        for(int i=0;i<n;i++){
            I f=fv[i]=fa[i];
            FOR(a,f)FOR(c,f)w[IX(a)][IX(c)]++;
            mark[f]=1;
        }
        for(int i=0;i<M;i++){
            int t[12];
            for(int j=0;j<M;j++) t[j]=w[i][j];
            sort(t,t+M);
            U z=0;
            for(int j=0;j<M;j++)z=(z<<5)|t[j];
            val[i]=z;
            twin[i]=B(i);
            for(int j=0;j<i;j++)if(val[i]==val[j]){
                I g=B(i)+B(j); bool ok=true;
                for(int p=0;p<n;p++){
                    I f=fv[p];
                    if((f&g)==B(i)&&!mark[f^g]){ok=false;break;}
                }
                if(ok){twin[i]|=B(j);twin[j]|=B(i);}
            }
        }
        for(int i=0;i<n;i++)mark[fa[i]]=0;
        rec(0,total);
        return best;
    }
} canon;

long long seen=0,rejected=0;
long long counter[20];
bool check(I *s){
    int d[11]={};I lnk[11]={};
    for(int j=0;j<40;j++)FOR(a,s[j]){int i=IX(a);d[i]++;lnk[i]|=s[j]^LO(a);}
    static int limit[11]={0,0,0,0,1,2,6,8,16,18,30};
    for(int i=0;i<11;i++)if(d[i]>limit[PC(lnk[i])]){counter[PC(lnk[i])]++;return false;}
    return true;
}
int main(int argc,char **argv){
    M=11;total=2047;int id=0;
    for(I i=0;i<=2047;i++)if(PC(i)==5)by5[id5[i]=id++]=i;
    char line[2048];
    while(fgets(line,sizeof(line),stdin)){
       if(!line[0])continue;
       int nf=atoi(strtok(line," \r\t\n"));
       assert(nf>=40&&nf<=56);
       U z=strtoull(strtok(NULL," \r\t\n"),NULL,10); assert(PC(z)==40);
       int n=0;I s[56];
       for(int i=0;i<nf;i++){
           I f=atoi(strtok(NULL," \r\t\n"));
           assert(f<=total&&PC(f)==5);
           if(z&D(i))s[n++]=f;
       }
       assert(n==40);seen++;
       if(argc>1&&atoi(argv[1])&&!check(s)){rejected++;continue;}
       auto key=canon.get(40,s);
       pool.insert(key);
    }
    vector<Key> out(pool.begin(),pool.end());
    sort(out.begin(),out.end());
    for(auto &k:out)show(k);
    fprintf(stderr,"seen=%lld rejected=%lld classes=%zu\n",seen,rejected,pool.size());
    for(int i=0;i<=10;i++)if(counter[i])fprintf(stderr,"%d:%lld ",i,counter[i]);fputs("\n",stderr);
    return 0;
}
