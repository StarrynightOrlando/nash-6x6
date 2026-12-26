/* All triangulated spheres on at most 12 vertices by splitting any vertex.
   Labelling by a rooted triangle traversal, no opaque hash comparison. */
#include <stdio.h>
#include <stdint.h>
#include <string.h>
#include <assert.h>
#include <stdlib.h>
#ifdef NDEBUG
#error assertions required
#endif
typedef uint16_t M;
#define bit(i) (1U<<(i))
#define forbits(v,x) for(unsigned v=(x);v;v&=v-1)
#define first(v) __builtin_ctz(v)
typedef struct { M face[20]; } Key;
typedef struct {int n,tab[32768]; Key a[8000];} Set;
static Set h[2];
int d,nt;
static M get(int a,int b,int c){return bit(a)|bit(b)|bit(c);}
static int cmp(const void *p,const void *q){return *(const M*)p-*(const M*)q;}
void record(Key k,int n,Set *dest,int *val){
 int nf=2*n-4; M opp[4096]={0};int deg[12]={0};
 for(int i=0;i<nf;i++){
  int f=k.face[i];forbits(v,f){
   int b=bit(first(v));deg[first(v)]++;opp[f^b]|=b;
  }
 }
 if(n==12){
  for(int j=0;j<n;j++)if(deg[j]&1)return;
 }
 int prefix=-1;Key best;
 for(int i=0;i<nf;i++){
  int f=k.face[i];
  forbits(x,f)forbits(y,f^bit(first(x))){
   int a=first(x),b=first(y),c=first(f^bit(a)^bit(b));
   int pre=(deg[a]*16+deg[b])*16+deg[c];
   if(pre<prefix)continue;
   int queue[12]={a,b,c},idx[12]={0};idx[a]=1;idx[b]=2;idx[c]=4;
   int got=3;
   /* Explore edges whose two endpoints have already been canonically
      labelled. A seen triangle gives the third label on one side. */
   for(int t=0;t<got;t++){
    int u=queue[t];
    for(int q=0;q<got&&got<n;q++)if(q!=t){
     M r=opp[bit(u)|bit(queue[q])];
     if(!r)continue;
     int v=first(r),w=first(r^bit(v));
     if((!idx[v])!=(!idx[w])){
      int z=idx[v]?w:v;queue[got]=z;idx[z]=bit(got);got++;
     }
    }
   }
   for(int passes=0;got<n;passes++){
    assert(passes<n);
    for(int t=0;t<got;t++)for(int q=t+1;q<got;q++){
     M r=opp[bit(queue[t])|bit(queue[q])];if(!r)continue;
     int v=first(r),w=first(r^bit(v));
     if((!idx[v])!=(!idx[w])){int z=idx[v]?w:v;queue[got]=z;idx[z]=bit(got);got++;}
    }
   }
   Key data={{0}};
   for(int k0=0;k0<nf;k0++)forbits(p,k.face[k0])data.face[k0]|=idx[first(p)];
   qsort(data.face,nf,sizeof(M),cmp);
   if(pre>prefix||memcmp(&data,&best,sizeof(Key))<0){prefix=pre;best=data;}
  }
 }
 uint32_t hash=17;for(int i=0;i<nf;i++)hash=hash*1000003u+best.face[i];
 hash=(hash>>12)&32767;
 while(dest->tab[hash]){
  if(!memcmp(&dest->a[dest->tab[hash]-1],&best,sizeof(Key)))return;
  hash=(hash+1)&32767;
 }
 assert(dest->n<8000);dest->a[dest->n]=best;dest->tab[hash]=++dest->n;
 for(int j=0;j<n;j++)if(deg[j]&1)return;
 (*val)++;
 printf("%d",n);for(int j=0;j<nf;j++)printf(" %d",best.face[j]);puts("");
}
void generate(Key *k,Set *dest,int *even){
 for(int x=0;x<d;x++){
  int adj[12]={0};int m=0,ring[12]={0};int root=-1;int s=0;Key Q={{0}};
  for(int i=0;i<nt;i++){
   int f=k->face[i];
   if(f&bit(x)){
    int a=first(f^bit(x)),b=first(f^bit(x)^bit(a));root=a;
    adj[a]|=bit(b);adj[b]|=bit(a);m++;
   }else Q.face[s++]=f;
  }
  ring[0]=root;
  for(int j=1;j<m;j++)ring[j]=first(adj[ring[j-1]]&~(j>=2?bit(ring[j-2]):0u));
  for(int a=0;a<m-1;a++)for(int b=a+1;b<m;b++){
    for(int j=0;j<m;j++)Q.face[s+j]=get(ring[j],ring[(j+1)%m],a<=j&&j<b?d:x);
    Q.face[nt]=get(x,d,ring[a]);Q.face[nt+1]=get(x,d,ring[b]);
    record(Q,d+1,dest,even);
  }
 }
}
int main(){
 h[0].n=1;h[0].a[0]=(Key){{7,11,13,14}};
 for(d=4;d<12;d++){
  int val=0;nt=2*d-4;Set *dest=&h[(d+1)&1],*src=&h[d&1];
  memset(dest,0,sizeof(Set));for(int i=0;i<src->n;i++)generate(&src->a[i],dest,&val);
  fprintf(stderr,"%d %d %d\n",d+1,dest->n,val);
 }
}
