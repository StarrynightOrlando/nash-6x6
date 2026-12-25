/* Exhaustive necessary first-side screen.  A mask in F denotes a tetrahedron.
   A bit in a uint64_t denotes one of at most 44 such tetrahedra. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
typedef uint64_t U;
#define B(i) (1ULL<<(i))
#define pc __builtin_popcountll
#define low __builtin_ctzll
#define EACH(i,w) for(U i=(w);i;i&=i-1)
#define ONE(w) ((w)&(-(w)))
int K=17,limit,n,base[48],F[48],id,src;
U adj[48],nb[48],star[2048],odd[64],edgemap[1024];
int nt,eo[2048][6],tri[2048][4],ridge[2048],fnum;
long long counter[6][12];
int balanced(U A,int k){ /* Test bipartiteness after at most |A|-2k deletions. */
 int r=pc(A)-2*k;
 if(r<0)return 0;
 U pack=0,cycle=0;
 for(int i=0;i<nt;i++){
  U w=odd[i];
  if(!(w&pack)&&(w&A)==w){
   if(--r<0)return 0;
   if(!cycle)cycle=w;
   pack|=w;
  }
 }
 if(!cycle){
  U left=A;

  while(left){
   U p=ONE(left),q=0,front=p;
   left^=p;
   int parent[48],t=0;
   parent[low(p)]=-1;
   while(front){
    U nxt=0;
    EACH(it,front){
     int i=low(it); U w=nb[i]&A;
     U bad=w&((t&1)?q:p);
     if(bad){
      int j=low(bad);
      for(int a=i;a!=-1;a=parent[a])cycle|=B(a);
      U other=0;
      while(!(cycle&B(j))){other|=B(j);j=parent[j];}
      for(int a=parent[j];a!=-1;a=parent[a])cycle^=B(a);
      cycle|=other; goto branch;
     }
     w&=left;left^=w;nxt|=w;
     EACH(h,w)parent[low(h)]=i;
    }
    if(++t&1)q|=nxt;else p|=nxt;
    front=nxt;
   }

  }
  /* The cardinalities of the two colors might be unequal.
     Keep all bipartite cases as an over-approximation. */
  return 1;
 }
 branch:
 if(pc(A)<=2*k)return 0;
 EACH(x,cycle)if(balanced(A^ONE(x),k))return 1;
 return 0;
}
void screen(int nf,int deg){
 int budget=nf-2*K;
 if(budget<0)return;
 counter[1][deg]++;
 for(int i=0;i<nf;i++){
  int f=F[i];
  for(int j=0;j<6;j++)star[eo[f][j]]|=B(i);
 }
 int valid=1,num=0,tmp[60];U pack=0;
 for(int i=1;i<2048;i<<=1)for(int j=1;j<i;j<<=1){
  int e=i+j;U w=star[e];star[e]=0;
  int h=pc(w);
  if(h==1||h==2)valid=0;
  if(h%2){
   tmp[num++]=h;
   odd[num-1]=w;
   if(h==3&&!(pack&w)){pack|=w;budget--;}
  }
 }
 if(!valid||budget<0)return;
 nt=num;
 for(int i=1;i<num;i++){
  U x=odd[i];int h=tmp[i],j=i;
  for(;j&&tmp[j-1]>h;j--){odd[j]=odd[j-1];tmp[j]=tmp[j-1];}
  odd[j]=x;tmp[j]=h;
 }
 for(int i=0;i<num;i++)if(!(pack&odd[i])){
  if(--budget<0)return;
  pack|=odd[i];
 }
 counter[2][deg]++;
 memset(nb,0,sizeof(U)*nf);
 for(int i=0;i<nf;i++){
  int f=F[i];
  for(int j=0;j<4;j++){
   int t=tri[f][j],h=ridge[t]-1;
   if(h<0)ridge[t]=i+1;
   else{ridge[t]=0;nb[i]|=B(h);nb[h]|=B(i);}
  }
 }
 for(int i=0;i<nf;i++)if(pc(nb[i])!=4)valid=0;
 if(!valid){memset(ridge,0,sizeof ridge);return;}
 counter[3][deg]++;
 if(!balanced(B(nf)-1,K))return;
 counter[4][deg]++;
 printf("%d %d",src,id);
 for(int i=0;i<nf;i++)printf(" %d",F[i]);
 puts("");
}
int cmin,allow,maxb,req[8],minb[12],mxl[12];
void grow(U A,U cand,U blocked,int labels,int b,int h){
 int d=pc(labels);
 if(d>allow||b>maxb)return;
 /* h is the number of boundary triangles. */
 if(b>=d-3&&h==2*d-4&&b<=mxl[d]&&(req[10-d]&~labels)==0){
  counter[0][d]++;
  int q=0,ct[11]={0};
  EACH(x,(B(n)-1)^A)F[q++]=base[low(x)];
  EACH(x,A){
   int j=low(x);
   EACH(z,adj[j]&~A){
    int t=base[j]&base[low(z)];
    F[q++]=t|1024;
    if(q>44)abort();
   }
  }
  for(int j=0;j<q;j++)EACH(w,F[j])ct[low(w)]++;
  int check=1;
  for(int j=0;j<10;j++)if(ct[j]<2*d-4||ct[j]>16)check=0;
  if(check)screen(q,d);
 }
 if(b==maxb)return;
 while(cand){
  int i=low(cand);
  cand^=B(i);blocked|=B(i);
  int l=labels|base[i];
  if(pc(l)>allow)continue;
  int hh=h+4-2*pc(adj[i]&A);
  if(hh<4||hh>2*allow-4+4*(maxb-b-1))continue;
  grow(A|B(i),cand|(adj[i]&~blocked),blocked,l,b+1,hh);
 }
}
void ten(){
 int s0=35-n,v[10]={0};
 cmin=1;
 for(int j=0;j<n;j++){
  adj[j]=0;
  EACH(w,base[j])v[low(w)]++;
  for(int i=0;i<j;i++)if(pc(base[i]&base[j])==3){adj[i]|=B(j);adj[j]|=B(i);}
 }
 for(int j=0;j<10;j++){
  v[j]=9-(v[j]+4)/2;
  if(v[j]>cmin)cmin=v[j];
 }
 allow=10-cmin;
 maxb=0;
 for(int d=4;d<=allow;d++){
  int c=10-d;
  req[c]=0;
  for(int j=0;j<10;j++)if(v[j]==c)req[c]|=1<<j;
  int amax=44-2*K-c-s0;
  if(c==1){if(amax>1)amax=1;if(s0+1+amax>5)amax=4-s0;}
  int a2=(d-3)*(d-4)/2;
  if(amax>a2)amax=a2;
  mxl[d]=d-3+amax;
  if(amax>=0&&mxl[d]>maxb)maxb=mxl[d];
 }
 if(!maxb)return;
 for(int j=0;j<n;j++)grow(B(j),adj[j]&~(B(j+1)-1),B(j+1)-1,base[j],1,4);
}
int main(int argc,char**argv){
 if(argc<3)return 1;
 src=atoi(argv[1]);K=atoi(argv[2]);
 int lo=argc>3?atoi(argv[3]):0,hi=argc>4?atoi(argv[4]):1000000;
 for(int f=0;f<2048;f++)if(pc(f)==4){
  int s=0,q=0;
  EACH(x,f){
   tri[f][s++]=f^ONE(x);
   EACH(z,x^ONE(x))eo[f][q++]=ONE(x)|ONE(z);
  }
 }
 char line[1024];
 while(fgets(line,sizeof line,stdin)){
  char *e=line;
  id=strtol(e,&e,10);
  if(id<lo||id>=hi)continue;
  n=0;
  while(1){int a=strtol(e,&e,10);if(!a)break;F[n]=base[n]=a;n++;}
  if(src==11)screen(n,10);else ten();
 }
 for(int j=4;j<=10;j++)if(counter[1][j])fprintf(stderr,"d=%d %lld %lld %lld %lld %lld\n",j,counter[0][j],counter[1][j],counter[2][j],counter[3][j],counter[4][j]);
 return 0;
}
