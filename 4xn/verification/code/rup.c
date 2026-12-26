/* RUP only. Process every addition, no deletion or RAT steps.
   Arguments: a one-clause-per-line DIMACS file and an ASCII RUP file. */
#include <stdio.h>
#include <stdlib.h>
#include <assert.h>
#include <string.h>
#ifdef NDEBUG
#error assertions required
#endif
typedef struct Clause {struct Clause *next[2];int n;int x[];} Clause;
int N,*trail,*val,ntrail,seen_empty,base_conflict;
Clause **watch;
int set(int t){
 if(val[t])return val[t]==1;
 trail[ntrail++]=t;
 val[t]=1;val[-t]=-1;return 1;
}
int propagate(int q){
 while(q<ntrail){
  int t=-trail[q++];
  Clause **p=&watch[t];
  while(*p){
   Clause *c=*p;
   int i=c->x[1]==t,other=c->x[i^1];
   assert(c->x[i]==t);
   if(val[other]==1){p=&c->next[i];continue;}
   int j=2;
   while(j<c->n&&val[c->x[j]]==-1)j++;
   if(j==c->n){
    if(!set(other))return 0;
    p=&c->next[i];
   }else{
    *p=c->next[i];
    int h=c->x[j];
    c->x[i]=h;c->x[j]=t;
    c->next[i]=watch[h];watch[h]=c;
   }
  }
 }
 return 1;
}
void add(int *a,int n){
 if(base_conflict)return;
 int u=0;
 for(int i=0;i<n;i++){
  if(val[a[i]]==1)return;
  if(val[a[i]]==0)a[u++]=a[i];
 }
 if(!u){base_conflict=1;return;}
 if(u==1){
  int q=ntrail;
  base_conflict=!(set(a[0])&&propagate(q));return;
 }
 Clause *c=malloc(sizeof(Clause)+u*sizeof(int));
 assert(c);c->n=u;memcpy(c->x,a,u*sizeof(int));
 for(int i=0;i<2;i++){int z=a[i];c->next[i]=watch[z];watch[z]=c;}
}
int main(int argc,char **argv){
 assert(argc==3);
 FILE *f=fopen(argv[1],"r");int M;
 assert(f&&fscanf(f,"p cnf %d %d",&N,&M)==2);
 assert(N>0&&N<100000000&&M>0);
 /* Use a typed base, then shift by N elements, so [-N,N] is valid.
    Adding N directly to calloc's void* is a byte offset on some compilers. */
 size_t width=2*(size_t)N+1;
 val=calloc(width,sizeof *val);
 watch=calloc(width,sizeof *watch);
 int *mark=calloc(width,sizeof *mark);
 trail=malloc((N+1)*sizeof(int));int *a=malloc(width*sizeof *a);
 assert(val&&watch&&mark&&trail&&a);
 val+=N;watch+=N;mark+=N;
 for(int pass=0;pass<2;pass++){
  int tot=0,n=0,t;
  while(fscanf(f,"%d",&t)==1){
   assert(t>=-N&&t<=N);
   if(t){if(!mark[t]){assert((size_t)n+1<width);a[n++]=t;mark[t]=1;}continue;}
   tot++;
   for(int i=0;i<n;i++)mark[a[i]]=0;
   if(pass){
    int q=ntrail,ok=!base_conflict;
    for(int i=0;i<n&&ok;i++)ok=set(-a[i]);
    if(ok)ok=propagate(q);
    if(ok){fprintf(stderr,"not RUP: addition %d\n",tot);return 2;}
    while(ntrail>q){int x=trail[--ntrail];val[x]=val[-x]=0;}
    if(!n)seen_empty=1;
   }
   add(a,n);n=0;
  }
  assert(!n&&feof(f));fclose(f);
  if(!pass){assert(tot==M);f=fopen(argv[2],"r");assert(f);}
  else{assert(seen_empty);printf("verified UNSAT via %d RUP additions for %d clauses\n",tot,M);}
 }
 return 0;
}
