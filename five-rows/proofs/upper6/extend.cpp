/* Generate an over-cover of eligible simplicial 5-polytope facet tables.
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
static inline void readParent(){
    memset(star,0,sizeof star);
    memset(adj,0,sizeof adj);
    memset(pdeg,0,sizeof pdeg);
    memset(pvdeg,0,sizeof pvdeg);
    for(int j=0;j<nf;j++){
        I f=K[j];
        FOR(b,f)pdeg[IX(b)]++;
        for(I g=f;g;g=(g-1)&f) star[g]|=D(j);
        for(int k=0;k<j;k++)if(PC(f&K[k])==4){
            adj[j]|=D(k);adj[k]|=D(j);excl[j][k]=excl[k][j]=f&K[k];
        }
    }
    pn=0;parentmissing=0;
    for(int a=0;a<m;a++)for(int b=0;b<a;b++){
        U z=star[B(a)|B(b)];
        if(z)pairs[pn++]=z;else{parentmissing++;pvdeg[a]++;pvdeg[b]++;}
    }
    for(int i=0;i<nf;i++)assert(PC(adj[i])==5);
    assert(nf==(m-3)*(m-4)-2*parentmissing);
}
int capTable[20]={};
static bool validSign(int cnt,I *F); // see below
int doSign=1;
inline void process(int nA,U A,int ncut,I vle,int q){
    nums[5]++;
    U other=(D(nf)-1)^A;
    int newlost=m-PC(vle);
    int resto=q-newlost-parentmissing;
    if(resto<0||resto>maxmissing)return;
    int nnew=nf-nA+ncut;
    if(nnew<40&&M==11)return;
    // The chosen root minimizes the visible facet count. For other vertices
    // use an upper bound on the number of edges they could restore.
    int newscore=nA+2*m-6;
    int rem[12],r[12];memcpy(rem,pdeg,sizeof rem);memcpy(r,pvdeg,sizeof r);
    int used=0;
    for(int j=0;j<m;j++){
        auto a=star[B(j)]&A;
        if(!a){r[j]++;continue;}
        if(a==star[B(j)])return;
        if(rem[j]+3*PC(a)+2*q<newscore)return;
    }
    if(resto||parentmissing<maxmissing){
        int nr=0;
        for(int a=0;a<m;a++)for(int b=0;b<a;b++){
            U z=star[B(a)|B(b)];
            if(z&&!(z&other)){nr++;r[a]++;r[b]++;}
        }
        if(nr!=resto)return;
    }else{
        for(int k=0;k<pn;k++)if(!(pairs[k]&other))return;
    }
    nums[6]++;
    int c=0;
    FOR(a,other)F[c++]=K[IX(a)];
    FOR(a,A){
        int x=IX(a);
        FOR(l,K[x])rem[IX(l)]--;
        FOR(k,adj[x]&other){
           I u=excl[x][IX(k)];
           F[c++]=u|B(m);
           FOR(l,u)rem[IX(l)]++;
        }
    }
    assert(c==nnew);
    int need=resto;
    for(int j=0;j<m;j++){
        if(rem[j]+2*q<newscore)return;
        need+=max(0,(newscore-rem[j]-2*r[j]+1)/2);
    }
    if(need>((M>=8)?4:5)*q)return;
    nums[7]++;
    if(!connected(other))return;
    for(int x=0;x<m;x++)if(!connected(star[B(x)]&A)||!connected(star[B(x)]&other))return;
    for(int x=0;x<pn;x++)if(!connected(pairs[x]&A)||!connected(pairs[x]&other))return;
    nums[8]++;
    static int occ[H];
    bool good=true;
    for(int j=nf-nA;j<c;j++){
        I u=F[j]^B(m);
        FOR(t,u)if(++occ[u^LO(t)]>2)good=false;
    }
    for(int j=nf-nA;j<c;j++){I u=F[j]^B(m);FOR(t,u)occ[u^LO(t)]=0;}
    if(!good)return;
    nums[9]++;
    if(M==11){
       extern void finalStep(int,I*,int);
       finalStep(c,F,q);
       return;
    }
    auto key=canon.get(c,F);
    if(pool.count(key))return;
    nums[10]++;
    if(doSign&&!validSign(c,F))return;
    nums[11]++; freq[q][nA]++;tally[q]++;
    pool.insert(key);
}
void finalStep(int c,I *F,int q){nums[10]++;tally[q]++;}

static int ori(I face,I a){return (PC(face&(a-1))&1)?-1:1;}
struct Rel{int u[6];};
static vector<Rel> gp;
static vector<I> sevens,fives;
void rels(){
  int count=0;
  for(I f=1;f<=total;f++){
   if(PC(f)==5){
     fives.push_back(f);
     id5[f]=count;by5[count++]=f;
     int k=0;
     FOR(u,f) {
       int l=0;
       FOR(v,u&(u-1))subsets[f][k++]=LO(u)+LO(v);
     }
   }
   if(PC(f)==7)sevens.push_back(f);
   if(PC(f)==4){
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
void expand(U A,U todo,U banned,int nA,int cut,I vle){
   nums[0]++;
   int nr=m-PC(vle);
   int q=parentmissing+(nA+2*m-6-cut)/2;
   if(q>=parentmissing+nr&&q<=maxmissing&&capTable[q]>=nA){
       nums[1]++;
       process(nA,A,cut,vle,q);
   }
   if(nA==MAXA)return;
   if(nr>MAXA-nA+maxmissing-parentmissing)return;
   while(todo){
      int j=IX(todo); U bit=LO(todo);
      todo^=bit; banned|=bit;
      int dx=PC(adj[j]&A);

      expand(A|bit,todo|(adj[j]&~banned),banned,nA+1,cut+5-2*dx,vle|K[j]);
   }
}
static void run(){
   readParent(); if(parentmissing>maxmissing)return;
   for(int j=0;j<nf;j++){
       U b=D(j);
       expand(b,adj[j]&~(2*b-1),2*b-1,1,5,K[j]);
   }
}
int main(int argc,char **argv){
  if(argc<3){fprintf(stderr,"M maxmissing [sign=1] [limit] [start] [width] [stride] [skip]\n");return 2;}
  M=atoi(argv[1]);m=M-1;maxmissing=atoi(argv[2]);
  if(argc>3)doSign=atoi(argv[3]);
  int num=argc>4?atoi(argv[4]):1000000000;
  int start=argc>5?atoi(argv[5]):0;
  int parts=argc>6?atoi(argv[6]):1;
  int stride=argc>7?atoi(argv[7]):1;
  int skip=argc>8?atoi(argv[8]):0;
  assert(M>=6&&M<=11&&maxmissing>=0&&maxmissing<=8);
  full=B(m)-1;total=B(M)-1;
  rels();
  if(M==6){for(int i=0;i<6;i++)printf("%u ",total^B(i));puts("");return 0;}
  for(int q=0;q<=maxmissing;q++){
    int c=5*(M-3)*(M-4)-10*q+4*q+(M>=8?8:10)*q;
    capTable[q]=c/M-2*m+6;
    MAXA=max(MAXA,capTable[q]);
  }
  if(argc>9&&atoi(argv[9])>0)MAXA=min(MAXA,atoi(argv[9]));
  fprintf(stderr,"m=%d -> M=%d maxmissing=%d maxpatch=%d rels=%zu\n",m,M,maxmissing,MAXA,gp.size());
  char line[2048]; int seen=-1;
  while(fgets(line,sizeof(line),stdin)){
    seen++;
    if(seen<start||(seen-start)%stride>=parts)continue;
    if(cntin>=num)break;
    nf=0;
    for(char *t=strtok(line," \r\t\n");t;t=strtok(NULL," \r\t\n"))K[nf++]=atoi(t);
    if(!nf)continue;
    if((m-3)*(m-4)-2*skip<nf)continue;
    cntin++;
    run();
    if(cntin%10000==0)fprintf(stderr,"parent=%lld pool=%zu leaves=%lld %.2f sec\n",cntin,pool.size(),nums[9],double(clock())/CLOCKS_PER_SEC);
  }
  vector<Key> out(pool.begin(),pool.end());
  sort(out.begin(),out.end());
  for(auto &k:out)show(k);
  fprintf(stderr,"end parents=%lld pool=%zu %.2f sec\n",cntin,pool.size(),double(clock())/CLOCKS_PER_SEC);
  for(int i=0;i<13;i++)fprintf(stderr,"%d=%lld ",i,nums[i]);
  fputs("\n",stderr);
  for(int q=0;q<=maxmissing;q++){
    fprintf(stderr,"missing %d -> %lld :",q,tally[q]);
    for(int j=0;j<=MAXA;j++)if(freq[q][j])fprintf(stderr," %d=%lld",j,freq[q][j]);
fputs("\n",stderr);
  }
  return 0;
}
