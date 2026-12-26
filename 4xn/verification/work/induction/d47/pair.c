/* Pair inversion after two projected-full vertices with cycles 5 and 7.
   Base has eleven labels. Generate it by one insertion on the ten-point table. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <assert.h>
#ifdef NDEBUG
#error keep assertions enabled
#endif
typedef uint64_t U;
#define b(x) ((U)1<<(x))
#define ix(x) __builtin_ctzll(x)
#define pc(x) __builtin_popcountll(x)
#define one(x) ((x)&(-(x)))
#define each(i,x) for(U i=(x);i;i&=i-1)
static unsigned cell[45],op[2048],pairlist[8192][6],edges[78],B[44],F[65],tri[8192][4];
static U adj[36],ALL,star[2048],dg[1024];
static int n,m,row,t0;
static long long cnt[20][8];
static int multiplicity[8192],ridges[8192];
static int pairdeg[2048],Q=7;
static inline void oneStar(int e,U scope,int apex,int *l){
 each(j,scope){
  int w=B[ix(j)]^e;
  each(p,e)F[(*l)++]=apex|one(p)|w;
 }
}
static void emit(int l,int R){
 cnt[t0][3]++;
 assert(l==65-Q);
 int odd=0,three=0;
 for(int k=0;k<l;k++){
  int f=F[k];
  for(int j=0;j<6;j++)multiplicity[pairlist[f][j]]++;
 }
 int v=0,t[13]={0},o[13]={0};
 for(int h=0;h<78;h++){
  int e=edges[h],s=multiplicity[e];multiplicity[e]=0;
  if(s<3)continue;
  v++;
  if(s%2){
   odd++;
   each(w,e)o[ix(w)]++;
   if(s==3){three++;each(w,e)t[ix(w)]++;}
  }
 }
 if(v!=78-Q||odd>4*(Q==4?7:6)||three>2*(Q==4?7:6))return;
 cnt[t0][4]++;
 int budget=4*(Q==4?7:6);
 for(int j=0;j<13;j++){
  int need=t[j]>(o[j]+1)/2?t[j]:(o[j]+1)/2;
  if(need>0)budget-=need+(need&1);
 }
 if(budget<0)return;
 cnt[t0][5]++;
 int valid=1;
 for(int j=0;j<l;j++)for(int k=0;k<4;k++)ridges[tri[F[j]][k]]++;
 for(int j=0;j<l;j++)for(int k=0;k<4;k++){
  int q=tri[F[j]][k];
  if(ridges[q]&&ridges[q]!=2)valid=0;
  ridges[q]=0;
 }
 if(!valid)return;
 cnt[t0][6]++;
 printf("%d",row);
 for(int j=0;j<l;j++)printf(" %d",F[j]);
 putchar('\n');
}
static int length[2048];
static void shared(int e,int f,int g){
 /* f and g are unshared. Around e the two retained arcs have lengths
    10-deg(f),10-deg(g), with the corresponding centers in them. */
 cnt[t0][2]++;
 int cyc[12],w[12],L=length[e];U s=star[e];
 int p=ix(s);s^=b(p);w[0]=p;
 int r=B[p]^e;cyc[0]=one(r);cyc[1]=r^cyc[0];
 for(int j=1;j<L;j++){
  U o=0;each(q,s)if(B[ix(q)]&cyc[j])o|=one(q);
  if(pc(o)!=1)return;
  s^=o;w[j]=ix(o);cyc[j+1]=B[w[j]]^e^cyc[j];
 }
 if(cyc[L]!=cyc[0])return;
 int h=0;
 each(z,(b(m)-1)&~(star[e]|star[f]|star[g]))F[h++]=B[ix(z)];
 oneStar(f,star[f]&~star[e],2048,&h);
 oneStar(g,star[g]&~star[e],4096,&h);
 int a=10-length[f];assert(L-a==10-length[g]);
 for(int p=0;p<L;p++){
  U arc=0;
  for(int j=0;j<a;j++)arc|=b(w[(p+j)%L]);
  if(!(arc&star[f])||(arc&star[g]))continue;
  int l=h;
  oneStar(e,arc&~star[f],2048,&l);
  oneStar(e,(star[e]^arc)&~star[g],4096,&l);
  each(u,e){F[l++]=6144|one(u)|cyc[p];F[l++]=6144|one(u)|cyc[(p+a)%L];}
  emit(l,3);
 }
}
static void disjoint(int a,int e,int f,int d){
 cnt[t0][2]++;
 int l=0;
 each(z,(b(m)-1)&~(star[a]|star[e]|star[f]|star[d]))F[l++]=B[ix(z)];
 oneStar(a,star[a]&~star[e],2048,&l);
 oneStar(e,star[e]&~(star[a]|star[f]),2048,&l);
 oneStar(f,star[f]&~(star[e]|star[d]),4096,&l);
 oneStar(d,star[d]&~star[f],4096,&l);
 each(x,e)each(y,f)F[l++]=6144|one(x)|one(y);
 emit(l,4);
}
static int bmax,force;
static void check(U A,int R){
 cnt[t0][0]++;
 int N=0;each(w,ALL^A)B[N++]=cell[ix(w)];
 each(w,A){int i=ix(w);each(j,adj[i]&~A)B[N++]=1024|(cell[i]&cell[ix(j)]);}
 m=N;assert(m==44-Q+R);
 for(int j=0;j<55;j++)star[edges[j]]=0;
 for(int j=0;j<m;j++)for(int l=0;l<6;l++)star[pairlist[B[j]][l]]|=b(j);
 int n7=0,n6=0,miss[11]={0};
 for(int j=0;j<55;j++){int e=edges[j];
  length[e]=pc(star[e]);if(!length[e]){each(q,e)if(++miss[ix(q)]>bmax)return;}n7+=length[e]==7;n6+=length[e]==6;
 }
 if(R==3){
  if(!n7)return;
  cnt[t0][1]++;
  for(int j=0;j<55;j++){
   int e=edges[j],L=length[e];
   if(L!=6&&L!=8)continue;
   each(a,star[e]){
    int f=B[ix(a)]^e;
    if((length[f]!=5&&length[f]!=7)||((star[e]&star[f])!=one(a)))continue;
    each(t,a&(a-1)){
     int g=B[ix(t)]^e;
     if((length[g]!=5&&length[g]!=7)||L+length[f]+length[g]!=20)continue;
     if((star[e]&star[g])!=one(t)||(star[g]&star[f]))continue;
     shared(e,f,g);
    }
   }
  }
 }else{
  cnt[t0][1]++;
  for(int t=0;t<m;t++)each(x,B[t])if(one(x)==one(B[t])){
   each(y,x&(x-1)){
    int e=one(x)|one(y),f=B[t]^e;
    if((length[e]!=4&&length[e]!=6)||(length[f]!=4&&length[f]!=6)||(star[e]&star[f])!=b(t))continue;
    each(i,star[e]^b(t)){
     int a=B[ix(i)]^e;
     if(length[a]+length[e]!=11||(star[a]&star[f])||(star[a]&star[e])!=one(i))continue;
     each(j,star[f]^b(t)){
      int d=B[ix(j)]^f;
      if(length[d]+length[f]!=11||(star[d]&(star[e]|star[a]))||(star[d]&star[f])!=one(j))continue;
      disjoint(a,e,f,d);
     }
    }
   }
  }
 }
}
static void grow(U A,U frontier,U blocked,int used,int depth,int max,int R){
 if(depth==max){if(!(force&~used))check(A,R);return;}
 while(frontier){
  int j=ix(frontier);frontier^=b(j);blocked|=b(j);
  unsigned w=cell[j]&~used;
  if(!w)continue;
  assert(pc(w)==1);
  grow(A|b(j),frontier|(adj[j]&~blocked),blocked,used|w,depth+1,max,R);
 }
}
static void trees(int d,int R){
 for(int i=0;i<n;i++){U stop=b(i+1)-1;
  grow(b(i),adj[i]&~stop,stop,cell[i],1,d-3,R);}
}
static void rings(int d,int R){
 for(int i=0;i<45;i++){
  U base=dg[edges[i]],around=0;
  if(!base||pc(base)>d-2)continue;
  unsigned v=0;each(z,base){around|=adj[ix(z)];v|=cell[ix(z)];}
  assert(pc(v)==pc(base)+2);
  grow(base,around&~base,base,v,pc(base),d-2,R);
 }
}
static void wide(U A,U frontier,U blocked,int used,int depth,int max,int R){
 if(depth==max){
  if(pc(used)!=8)return;
  int q=0;each(v,A)q+=pc(adj[ix(v)]&A);
  if(q==16)check(A,R);
  return;
 }
 while(frontier){
  int j=ix(frontier);frontier^=b(j);blocked|=b(j);
  unsigned w=used|cell[j];if(pc(w)>8||pc(w)+max-depth-1<8)continue;
  wide(A|b(j),frontier|(adj[j]&~blocked),blocked,w,depth+1,max,R);
 }
}
static void run(void){
 memset(dg,0,sizeof dg);
 for(int i=0;i<n;i++){
  int f=cell[i];
  for(int j=0;j<4;j++)op[tri[f][j]]^=i;
  for(int j=0;j<6;j++)dg[pairlist[f][j]]|=b(i);
 }
 for(int i=0;i<n;i++){
  int f=cell[i];adj[i]=0;
  for(int j=0;j<4;j++)adj[i]|=b(op[tri[f][j]]^i);
  assert(pc(adj[i])==4);
 }
 for(int i=0;i<n;i++)for(int j=0;j<4;j++)op[tri[cell[i]][j]]=0;
 ALL=b(n)-1;
 if(Q==4){if(n==35){t0=0;bmax=1;trees(9,3);}return;}
 int miss[10]={0};
 for(int h=0;h<45;h++)if(!dg[edges[h]])each(v,edges[h])miss[ix(v)]++;
 for(int R=3;R<=4;R++)for(int d=1;d<=7-R;d++){
  int a=7-R-d-(35-n);if(a<0||a>2||(d==1&&a>1))continue;
  bmax=d;force=0;int ok=1;
  for(int v=0;v<10;v++){if(miss[v]>d)ok=0;else if(miss[v]==d)force|=b(v);}
  if(!ok||pc(force)>10-d)continue;
  t0=(R-3)*10+(d-1)*3+a;
  if(a==0)trees(10-d,R);
  else if(a==1)rings(10-d,R);
  else{
   assert(d==2&&n==35);for(int i=0;i<n;i++){U stop=b(i+1)-1;
    wide(b(i),adj[i]&~stop,stop,cell[i],1,7,R);}
  }
 }

}
int main(int argc,char**argv){
 int parts=1,part=0;Q=atoi(argv[1]);assert(Q==4||Q==7);
 int k=0;
 for(int f=0;f<8192;f++){
  if(pc(f)==2)edges[k++]=f;
  if(pc(f)==4){
   int a=0,c=0;each(j,f){tri[f][c++]=f^one(j);each(z,j&(j-1))pairlist[f][a++]=one(j)|one(z);}
  }
 }
 char ln[1024];
 while(fgets(ln,sizeof ln,stdin)){
  char *p=ln;row=(int)strtol(p,&p,10);n=0;
  if(row%parts!=part)continue;
  for(;;){int f=(int)strtol(p,&p,10);if(!f)break;cell[n++]=f;}
  if(Q==4&&n==44){t0=1;bmax=0;ALL=b(44)-1;check(0,4);}
  else if(Q==4&&n==35)run();
  else if(Q==7&&n>=32)run();
 }
 for(int t=0;t<20;t++)if(cnt[t][0]){fprintf(stderr,"%d",t);for(int k=0;k<7;k++)fprintf(stderr," %lld",cnt[t][k]);fputc('\n',stderr);}
}
