/* RUP only. Process every addition, no deletion or RAT steps.
   Arguments: a one-clause-per-line DIMACS file and an ASCII RUP file. */
#include <stdio.h>
#include <stdlib.h>
#include <assert.h>
#include <string.h>
#ifdef NDEBUG
#error assertions required
#endif
typedef struct Clause {struct Clause *prev;struct Clause *next[2];int n;int x[];} Clause;
int N,*trail,*val,ntrail,seen_empty,base_conflict;
Clause **watch,*heap;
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
 assert(c);c->prev=heap;heap=c;c->n=u;memcpy(c->x,a,u*sizeof(int));
 for(int i=0;i<2;i++){int z=a[i];c->next[i]=watch[z];watch[z]=c;}
}

#ifdef _WIN32
__declspec(dllexport)
#endif
int verify(int nv,int nbase,int nproof,int *atoms,int size){
 N=nv;ntrail=seen_empty=base_conflict=0;heap=NULL;
 val=(int*)calloc(2*N+1,sizeof(int))+N;
 watch=(Clause**)calloc(2*N+1,sizeof(Clause*))+N;
 trail=malloc((N+1)*sizeof(int));int *a=malloc((N+1)*sizeof(int));
 int *mark=(int*)calloc(2*N+1,sizeof(int))+N;
 int n=0,tot=0,result=0;
 for(int pos=0;pos<size;pos++){
  int t=atoms[pos];
  assert(t>=-N&&t<=N);
  if(t){if(!mark[t]){assert(n<N);a[n++]=t;mark[t]=1;}continue;}
  tot++;
  for(int i=0;i<n;i++)mark[a[i]]=0;
  if(tot>nbase){
   int q=ntrail,ok=!base_conflict;
   for(int i=0;i<n&&ok;i++)ok=set(-a[i]);
   if(ok)ok=propagate(q);
   if(ok){result=tot-nbase;break;}
   while(ntrail>q){int x=trail[--ntrail];val[x]=val[-x]=0;}
   if(!n)seen_empty=1;
  }
  add(a,n);n=0;
 }
 if(!result&&(n||tot!=nbase+nproof||!seen_empty))result=-1;
 while(heap){Clause *tmp=heap;heap=heap->prev;free(tmp);}
 free(val-N);free(watch-N);free(trail);free(a);free(mark-N);
 return result;
}

