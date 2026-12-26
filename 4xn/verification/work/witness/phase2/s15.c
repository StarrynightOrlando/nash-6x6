/* Exhaustive necessary first-side screen.  A mask in F denotes a tetrahedron.
   A bit in a __uint128_t denotes one of at most 44 such tetrahedra. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
typedef __uint128_t U;
#define B(i) ((U)1<<(i))
#define pc(x) (__builtin_popcountll((U)(x)) + __builtin_popcountll(((U)(x))>>64))
#define low(x) ((uint64_t)(x)?__builtin_ctzll((uint64_t)(x)):64+__builtin_ctzll(((U)(x))>>64))
#define EACH(i,w) for(U i=(w);i;i&=i-1)
#define ONE(w) ((w)&(-(w)))
int K=17,limit,n,base[98],F[98],id,src;
U adj[98],nb[98],star[32768],odd[128],edgemap[1024];
int nt,eo[32768][6],tri[32768][4],ridge[32768],fnum;
long long counter[6][12];
int balanced(U A,int k,U fixed){ /* Test bipartiteness after at most |A|-2k deletions. */
 int r=pc(A)-2*k;
 if(r<0)return 0;
 U pack=0,cycle=0;
 for(int i=0;i<nt;i++){
  U w=odd[i];
  if((w&A)==w){w&=~fixed;if(!w)return 0;if(w&pack)continue;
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
   int parent[98],t=0;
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
 EACH(x,cycle&~fixed){if(balanced(A^ONE(x),k,fixed))return 1;fixed|=ONE(x);}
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
 int valid=1,num=0,tmp[128];U pack=0;
 for(int i=1;i<32768;i<<=1)for(int j=1;j<i;j<<=1){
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
 if(!balanced(B(nf)-1,K,0))return;
 counter[4][deg]++;
 printf("%d %d",src,id);
 for(int i=0;i<nf;i++)printf(" %d",F[i]);
 puts("");
}

int main(int argc,char **argv){
 src=15; K=atoi(argv[1]);
 for(int f=0;f<32768;f++)if(pc(f)==4){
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
  n=0;
  while(1){int a=strtol(e,&e,10);if(!a)break;F[n++]=a;}
  screen(n,10);
 }
 return 0;
}
