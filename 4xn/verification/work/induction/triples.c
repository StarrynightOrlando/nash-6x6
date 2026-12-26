/* Find the possible ten-point bases and the restored edge union.
   Each input line is id followed by facet masks. */
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <assert.h>
#include <string.h>
#ifdef NDEBUG
#error Assertions must remain enabled
#endif
typedef uint64_t U;
#define pc(x) __builtin_popcountll(x)
#define bit(i) (1ULL<<(i))
#define each(i,x) for(U i=(x);i;i&=(i-1))
#define one(i) ((i)&(-(i)))
static unsigned short Ed[45],E[7];
static U st[1024];
static int n,k,id,F[45],source,save;
static long long cnt[7][4];
static void rec(int t,int a,U covered,U pair,int sum){
  if(t==k){
    int tau=sum-(18+2*k);
    cnt[k][1]++;
    if(tau<0||tau>1||pc(pair)!=k-tau||pc(covered)!=n-17+source+2*tau)return;
    cnt[k][tau+2]++;
    if(!save || (k>=5 && tau))return;
    printf("%d %d",id,tau);
    for(int q=0;q<k;q++)printf(" %d",E[q]);
    putchar('\n');return;
  }
  for(int j=a;j<=45+t-k;j++){
    int e=Ed[j];U x=st[e];if(!x)continue;
    int u=sum+pc(x);
    if(u+pc(x)*(k-t-1)<18+2*k)break;
    if((pair&x)||pc(covered|x)>n-15+source)continue;
    int good=1;
    for(int q=0;q<t;q++)if((E[q]&e)&&(st[E[q]]&x)){good=0;break;}
    if(!good)continue;
    E[t]=e;rec(t+1,j+1,covered|x,pair|(x&covered),u);
  }
}
static int cmp(const void *p,const void *q){
  int i=*(const unsigned short*)p,j=*(const unsigned short*)q;
  int diff=pc(st[j])-pc(st[i]);
  return diff?diff:i-j;
}
int main(int argc,char **argv){
  assert(argc>=2);
  source=atoi(argv[1]);save=argc>2;
  int nn=0;
  for(int m=0;m<1024;m++) if(pc(m)==2) Ed[nn++]=m;
  assert(nn==45);char line[1024];
  while(fgets(line,sizeof line,stdin)){
    char *p=line;id=(int)strtol(p,&p,10);n=0;
    for(;;){int f=(int)strtol(p,&p,10);if(!f)break;F[n++]=f;}
    if(n<38-source||n>41-source)continue;
    k=n-35+source;assert(k>=3&&k<=6);cnt[k][0]++;
    memset(st,0,sizeof st);
    for(int i=0;i<n;++i)each(a,F[i])each(b,a&(a-1))st[one(a)|one(b)]|=bit(i);
    qsort(Ed,45,sizeof(*Ed),cmp);rec(0,0,0,0,0);
  }
  for(int j=3;j<=6;j++)fprintf(stderr,"%d %lld %lld %lld %lld\n",j,cnt[j][0],cnt[j][1],cnt[j][2],cnt[j][3]);
}
