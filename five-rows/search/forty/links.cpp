/* Generate an over-cover of eligible simplicial 4-polytope facet tables.
   Parent M-1 -> M vertices. Each facet is a bit set with four set bits.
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
long long nums[32],freq[32][32],tally[32];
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
    array<U,4> f;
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
    for(int i=0;i<4;i++) FOR(j,K.f[i]) printf("%u ",by5[i*64+IX(j)]);
    puts("");
}
struct Canon {
    U val[12],tr[12],twin[12];
    int N,w[12][12];
    I perm[12],ne[12],fv[56];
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
            if(first||ans<best){best=ans;first=false;}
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
static inline bool connected(U a){
    if(!a)return true;
    U todo=LO(a);a^=todo;
    while(a&&todo){
       auto w=adj[IX(todo)]&a;
       todo=(todo&(todo-1))|w;
       a^=w;
    }
    return !a;
}

static bool validSign(int cnt,I *F);
int gpcheck=1;
int bound(int q){
   return M-4+(M>=7?q:2*q)/M;
}
static void process4(U A,int n,int cut,I V){
    int d=PC(V);
    if(cut!=2*d-4)return;
    int a=n-(d-3);
    int q=parentmissing+(m-d)+a;
    if(a<0||q>maxmissing||n>bound(q))return;
    U other=(D(nf)-1)^A;
    int rest=0;
    for(int j=0;j<m;j++)if(!(star[B(j)]&other))return;
    for(int j=0;j<pn;j++)rest+=!(pairs[j]&other);
    if(rest!=a||!connected(other))return;
    for(int j=0;j<m;j++)if(!connected(star[B(j)]&A)||!connected(star[B(j)]&other))return;
    for(int j=0;j<pn;j++)if(!connected(pairs[j]&A)||!connected(pairs[j]&other))return;
    int c=0;
    FOR(j,other)F[c++]=K[IX(j)];
    static int occ[H];
    bool good=true;
    FOR(i,A)FOR(j,adj[IX(i)]&other){
       I u=K[IX(i)]&K[IX(j)];
       F[c++]=u|B(m);
       FOR(l,u)if(++occ[u^LO(l)]>2)good=false;
    }
    for(int j=nf-n;j<c;j++){I u=F[j]^B(m);FOR(t,u)occ[u^LO(t)]=0;}
    assert(c==M*(M-3)/2-q);
    if(!good)return;
    nums[5]++;
    auto key=canon.get(c,F);
    if(pool.count(key))return;
    nums[6]++;
    if(gpcheck&&!validSign(c,F))return;
    pool.insert(key);tally[q]++;
}
void gen4(U A,U todo,U banned,int n,int cut,I seen){
   nums[0]++;
   process4(A,n,cut,seen);
   if(n==MAXA)return;
   while(todo){
      int j=IX(todo); U bit=LO(todo);
      todo^=bit; banned|=bit;
      gen4(A|bit,todo|(adj[j]&~banned),banned,n+1,cut+4-2*PC(adj[j]&A),seen|K[j]);
   }
}
static void run4(){
    memset(star,0,sizeof star);
    memset(adj,0,sizeof adj);
    for(int j=0;j<nf;j++){
        I f=K[j];
        for(I g=f;g;g=(g-1)&f) star[g]|=D(j);
        for(int k=0;k<j;k++)if(PC(f&K[k])==3){
            adj[j]|=D(k);adj[k]|=D(j);
        }
    }
    pn=0;parentmissing=0;
    for(int a=0;a<m;a++)for(int b=0;b<a;b++){
        U z=star[B(a)|B(b)];
        if(z)pairs[pn++]=z;else parentmissing++;
    }
    for(int i=0;i<nf;i++)assert(PC(adj[i])==4);
    assert(nf==m*(m-3)/2-parentmissing);
    for(int j=0;j<nf;j++){
       U b=D(j);
       gen4(b,adj[j]&~(2*b-1),2*b-1,1,4,K[j]);
    }
}
static int ori(I face,I a){return (PC(face&(a-1))&1)?-1:1;}
struct Rel{int u[6];};
static vector<Rel> gp;
static vector<I> sevens,fives;
void rels(){
  int count=0;
  for(I f=1;f<=total;f++){
   if(PC(f)==4){
     fives.push_back(f);
     id5[f]=count;by5[count++]=f;
     int k=0;
     FOR(u,f) {
       int l=0;
       FOR(v,u&(u-1))subsets[f][k++]=LO(u)+LO(v);
     }
   }
   if(PC(f)==6)sevens.push_back(f);
   if(PC(f)==3){
      I left=total^f;
      for(I g=left;g;g=(g-1)&left)if(PC(g)==4){
         I y[4];int k=0;
         FOR(t,g)y[k++]=LO(t);
         auto w=[&](int a,int b){return int(f|y[a]|y[b]);};
         gp.push_back({w(0,1),w(2,3),-w(0,2),w(1,3),w(0,3),w(1,2)});
      }
   }
  }
}
static bool validSign(int cnt,I *F){
    int sign[H]={},ap[56]={}; I face[H]={};
    for(int i=0;i<cnt;i++){
       I f=F[i];
       for(I h=f;h;h=(h-1)&f)face[h]=1;
    }
    face[0]=1;
    ap[0]=1;
    bool ch=true;
    while(ch){
       ch=false;
       for(int i=0;i<cnt;i++){
         I f=F[i];int z=ap[i];
         FOR(a,total^f){
           int t=sign[f|LO(a)]*ori(f,LO(a));
           if(z&&t&&t!=z)return false;
           if(t)z=t;
         }
         if(z&&!ap[i]){ch=true;ap[i]=z;}
         if(z)FOR(a,total^f)sign[f|LO(a)]=z*ori(f,LO(a));
       }
    }
    for(int i=0;i<cnt;i++)if(!ap[i])return false;
    nums[12]++;
    ch=true;
    while(ch){
       ch=false;
       for(I t:sevens){
         I p=0,n=0,r=0;
         FOR(i,t){
           I u=LO(i);
           int z=sign[t^u]*ori(t,u);
           if(z>0)p|=u;
           if(z<0)n|=u;
           if(z==0)r|=u;
         }
         if(face[p|r]||face[n|r])return false;
         FOR(i,r){
           I a=LO(i);
           int h=face[(p|r)^a],k=face[(n|r)^a];
           if(h&&k)return false;
           if(h||k){sign[t^a]=(h-k)*ori(t,a);ch=true;}
         }
       }
       for(I t:fives)if(!face[t]){
         int z=0;I r=0;
         FOR(i,total^t){
           I a=LO(i);
           int s=sign[t|a]*ori(t,a);
           if(!s)r|=a;
           else if(!z)z=s;
           else if(z!=s){z=0;r=1;break;}
         }
         if(!r)return false;
         if(z&&one(r)){sign[t|r]=-z*ori(t,r);ch=true;}
       }
       for(auto &e:gp){
         int pol=0,un=0,h=0,x=0;
         for(int j=0;j<6;j+=2){
            int a=e.u[j],b=e.u[j+1];
            int u=(a>0?sign[a]:-sign[-a]),v=sign[b];
            if(u*v){
                if(pol&&u*v!=pol){un=2;break;}
                pol=u*v;
            }else{
                un++;
                if(un==2)break;
                if(u){x=b;h=u;}else{x=abs(a);h=a<0?-v:v;}
            }
         }
         if(un==0)return false;
         if(un==1&&h){sign[x]=-pol*h;ch=true;}
       }
    }
    return true;
}

int main(int argc,char **argv){
  M=atoi(argv[1]);m=M-1;maxmissing=M*(M-5)/2;
  if(argc>2)gpcheck=atoi(argv[2]);
  assert(M>=5&&M<=10);
  full=B(m)-1;total=B(M)-1;
  rels();
  if(M==5){for(int i=0;i<5;i++)printf("%u ",total^B(i));puts("");return 0;}
  MAXA=bound(maxmissing);
  char line[2048];
  while(fgets(line,sizeof(line),stdin)){
    nf=0;
    for(char *t=strtok(line," \r\t\n");t;t=strtok(NULL," \r\t\n"))K[nf++]=atoi(t);
    if(!nf)continue;
    cntin++; run4();
  }
  vector<Key> out(pool.begin(),pool.end());
  sort(out.begin(),out.end());
  for(auto &k:out)show(k);
  fprintf(stderr,"M %d parents %lld pool %zu %.2f sec\n",M,cntin,pool.size(),double(clock())/CLOCKS_PER_SEC);
  for(int i=0;i<13;i++)if(nums[i])fprintf(stderr,"%d=%lld ",i,nums[i]);
  fputs("\n",stderr);
  for(int q=0;q<=maxmissing;q++)if(tally[q])fprintf(stderr,"q%d=%lld ",q,tally[q]);
  fputs("\n",stderr);
}
