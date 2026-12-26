#define main screen_main
#include "s15.c"
#undef main
#include <time.h>
#include <assert.h>

typedef unsigned long long ull;
typedef struct {U *array;size_t cap,size;} Hash;
typedef struct {U *data;size_t cap,size;} Vector;
int q,ft,loss,fac[80],indexof[1<<14],tested;
U table[11][256][28],link[80],E[1<<14];
long long generated[50];
static inline ull mix(U u){
 ull x=(ull)u ^ ((ull)(u>>64)*0xa0761d6478bd642full);
 x ^= x>>30;x*=0xbf58476d1ce4e5b9ull;
 x ^= x>>27;x*=0x94d049bb133111ebull;
 return x^(x>>31);
}
static inline U norm(U patch){
 U best=patch;
 for(int k=1;k<2*q;k++){
  U w=0;
  for(int j=0;j<(ft+7)/8;j++)w|=table[j][(int)(patch>>(8*j))&255][k];
  if(w<best)best=w;
 }
 return best;
}
static void add(Hash *h,Vector *v,U value){
 size_t i=mix(value)&(h->cap-1);
 while(h->array[i]){
  if(h->array[i]==value)return;
  i=(i+1)&(h->cap-1);
 }
 h->array[i]=value;h->size++;
 if(v->size==v->cap){v->cap*=2;v->data=realloc(v->data,sizeof(U)*v->cap);assert(v->data);}
 v->data[v->size++]=value;
 if(h->size*10>h->cap*7){
  assert(h->cap*2<((size_t)1<<26));
  h->cap*=2;free(h->array);h->array=calloc(h->cap,sizeof(U));assert(h->array);
  for(size_t j=0;j<v->size;j++){
   U y=v->data[j];size_t p=mix(y)&(h->cap-1);
   while(h->array[p])p=(p+1)&(h->cap-1);
   h->array[p]=y;
  }
 }
}
static void grow(U A,Hash *seen,Vector *next,int depth){
 U front=0;int labels=0;
 EACH(w,A){int j=low(w);front|=link[j];labels|=fac[j];}
 int d=pc(labels),a=depth-d+3;
 assert(a>=0&&a<=loss);
 if(q-d+a<=loss){
  n=0;
  EACH(w,(B(ft)-1)^A)F[n++]=fac[low(w)];
  EACH(w,A){int i=low(w);EACH(r,link[i]&~A)F[n++]=(fac[i]&fac[low(r)])|(1<<q);}
  assert(n==ft-depth+2*d-4);id=++tested;
  screen(n,10);
 }
 EACH(w,front&~A){
  int i=low(w);U glue=link[i]&A;
  if(pc(glue)==1){
   if(!(fac[i]&~labels))continue;
  }else if(pc(glue)==2&&a<loss){
   int g=low(glue),h=low(glue&(glue-1));
   int diag=fac[i]&~(fac[g]&fac[h]);
   assert(pc(diag)==2);
   if(E[diag]&A)continue;
  }else continue;
  generated[depth]++;
  add(seen,next,norm(A|B(i)));
 }
}
int main(int argc,char **argv){
 q=atoi(argv[1]);assert(q==12||q==14);src=q+1;
 K=atoi(argv[2]);loss=(q+1)*(q-2)/2-2*K;
 for(int f=0;f<1<<(q+1);f++)if(pc(f)==4){
  int s=0,h=0;
  EACH(x,f){tri[f][s++]=f^ONE(x);EACH(z,x^ONE(x))eo[f][h++]=ONE(x)|ONE(z);}
 }
 for(int i=0;i<q;i++)for(int j=i+2;j<q;j++)if(j-i!=q-1){
  int f=(1<<i)|(1<<j)|(1<<((i+1)%q))|(1<<((j+1)%q));fac[ft]=f;indexof[f]=ft++;
 }
 assert(ft==q*(q-3)/2);
 for(int i=0;i<ft;i++){
  for(int j=0;j<ft;j++)if(pc(fac[i]&fac[j])==3)link[i]|=B(j);
  assert(pc(link[i])==4);
  for(int j=0;j<6;j++)E[eo[fac[i]][j]]|=B(i);
  for(int s=0;s<2*q;s++){
   int g=0;EACH(x,fac[i])g|=1<<(((s<q?1:-1)*low(x)+s+q)%q);
   int pos=indexof[g];assert(fac[pos]==g);
   for(int a=0;a<256;a++)if((a>>(i&7))&1)table[i/8][a][s]|=B(pos);
  }
 }
 clock_t t0=clock();
 Vector layer={malloc(sizeof(U)*1024),1024,0};Hash initial={calloc(1024,sizeof(U)),1024,0};
 for(int j=0;j<ft;j++)add(&initial,&layer,norm(B(j)));
 free(initial.array);
 for(int depth=1;layer.size;depth++){
  Hash h={calloc(1024,sizeof(U)),1024,0};Vector next={malloc(sizeof(U)*1024),1024,0};
  for(size_t i=0;i<layer.size;i++)grow(layer.data[i],&h,&next,depth);
  fprintf(stderr,"depth %d level %llu transitions %lld tested %d packed %lld odd %lld bip %lld sec %.2f\n",depth,(ull)layer.size,generated[depth],tested,counter[2][10],counter[3][10],counter[4][10],(double)(clock()-t0)/CLOCKS_PER_SEC);
  fflush(stdout);fflush(stderr);free(h.array);free(layer.data);layer=next;
 }
 free(layer.data);return 0;
}
