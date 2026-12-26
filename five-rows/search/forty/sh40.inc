static int nc; static U group[96];
static I pairNo[48][48],outFaces[128][6];
void prepare(){
  nc=0;
  static U hold[2048];
  for(int j=0;j<nf;j++){
     FOR(i,full^K[j])hold[K[j]|LO(i)]|=D(j);
  }
  for(int k=0;k<1024;k++)if(hold[k]){
     if(PC(hold[k])>=3)group[nc++]=hold[k];
     hold[k]=0;
  }
}
static U pos[160],nbout[64];
static int ng,jj,ds[64],jF[64];
static void late(int np,int q,I *fr);
static inline void screen(U A,int n,int q,int* v,int*r){
   int rem=(M-3)*(M-4)-2*q-finalgoal;
   assert(M==11);
   int w=0,t=0;
   U other=(D(nf)-1)^A,occ=0,dbl=0;
   for(int i=0;i<nc;i++){
      U s=group[i]&other;
      int k=PC(s);
      if(k<3)continue;
      dbl|=occ&s;occ|=s;
      w+=k-2;pos[t++]=s;
   }
   U one=0,two=0,three=0;
   FOR(z,A){
       U h=adj[IX(z)]&other;
       w+=max(0,PC(h)-2);
       three|=two&h; two|=one&h;one|=h;
   }
   FOR(z,two)w+=PC(adj[IX(z)]&A)-1;
   if(w>2*rem)return;
   num[4]++;
   // The only new double uses within the old rows are the old
   // faces that share at least two cut edges.
   dbl|=occ&two;
   int oldcover=PC(dbl),common=0;
   FOR(z,A){
      U h=adj[IX(z)]&other;
      if(PC(h)>=3)common+=PC(h&two);
   }
   if(oldcover+common<w-rem)return;
   num[5]++;
   // Build new labels in a compact block after survivors of parent.
   U fresh[48]={};
   int j=0;
   int ind[56];
   I fr[56];
   FOR(p,other){
       int i=IX(p);
       fr[j]=K[i];ind[i]=j++;
   }
   for(int k=0;k<t;k++)pos[k]=__builtin_ia32_pext_di(pos[k],other);
   static U more[1024];
   I used[240];
   int nu=0;
   FOR(y,A){
       int i=IX(y);
       U z=adj[i]&other,h=0;
       FOR(c,z){
         int x=IX(c);I g=excl[i][x];
         fr[j]=g|B(m);
         U a=D(j++);
         fresh[x]|=a;h|=a;
         FOR(k,full^g){
           I p=g|LO(k);
           if(star[p])continue;
           if(!more[p])used[nu++]=p;
           more[p]|=a;
         }
       }
       if(PC(h)>=3)pos[t++]=h;
   }
   FOR(c,two){int x=IX(c);pos[t++]=fresh[x]|D(ind[x]);}
   assert(j==56-2*q);
   for(int i=0;i<nu;i++){
       U s=more[used[i]];more[used[i]]=0;
       if(PC(s)>=3){w+=PC(s)-2;pos[t++]=s;}
   }
   if(w>2*rem)return;
   num[6]++;
   occ=dbl=0;
   for(int i=0;i<t;i++){dbl|=occ&pos[i];occ|=pos[i];}
   if(w>rem+PC(dbl))return;
   int unmet=0;
   for(int i=0;i<t;i++)unmet+=max(0,PC(pos[i]&~dbl)-2);
   if(w+unmet>2*rem)return;
   num[7]++;
   ng=t;
   late(j,q,fr);
}
static inline U pickColor(U p){
    U r=0;
    while(p){int x=IX(p);r|=D(x);p&=nbout[x];}
    return r;
}
static U fullv;
static int need;
static U ou1,ou2;
static U st[11]; static int mx[11];static std::vector<U> accepted;
static bool ind(U avail,U chosen,int t,bool second){
    num[11]++;
    if(!t){
       for(int i=0;i<11;i++)if(PC(chosen&st[i])>mx[i])return false;
       for(auto u:accepted)if(!(u&chosen))return true;
       accepted.push_back(chosen);
       return false;
    }
    if(PC(avail)<t)return false;
    // Partition the candidate set into cliques; a prefix of t-1 cliques
    // can be skipped in branching.
    U r=avail;
    for(int j=1;j<t;j++){
        r^=pickColor(r);
        if(PC(r)<t-j)return false;
    }
    // Any completion meets the remaining set.
    FOR(z,r){
       U b=LO(z);avail^=b;
       if(ind(avail&~nbout[IX(z)],chosen|b,t-1,second))return true;
    }
    return false;
}
static inline bool graph(int np,I*fr){
    int edge=0;
    static U four[H];
    memset(nbout,0,np*sizeof(U));
    for(int i=0;i<np;i++){
       I f=fr[i];
       FOR(k,f){
           I u=f^LO(k);
           if(!four[u])four[u]=D(i);
           else{
               nbout[IX(four[u])]|=D(i);nbout[i]|=four[u];edge++;
               four[u]=0;
           }
       }
    }
    if(edge*2!=5*np){memset(four,0,sizeof four);return false;}
    return true;
}
static void late(int np,int q,I *fr){
   accepted.clear();
   if(!atlas::index.check(np,fr,np-finalgoal,mx,st))return;
   num[8]++;
   if(!graph(np,fr))return;
   fullv=D(np)-1;need=finalgoal/2;
   if(!ind(fullv,0,need,false))return;
   num[9]++;
   if(!validSign(np,fr))return;
   num[10]++;
   printf("%d",np);for(int i=0;i<np;i++)printf(" %u",fr[i]);
   puts("");
}
