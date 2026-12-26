/* Reconstruct the complement of three full-projection vertex stars.
   The three roots are pairwise adjacent, as checked separately. */
#define DRIVER
#include "corecheck.c"
extern int K,id,F[72];extern void use_init(void);extern void screen(int,int);
typedef struct {
 unsigned short slots[100];
 V open,pos;
} State;
static long long steps[40],extra[30];
static unsigned ABC[240][3],numF,uLeft,cold0,gtop[1024],vdeg[10];
static V vtri[10],te[45],fullB,L0,L1,starts[3];
static Choice *owner[3];
static int LIMUP,LOMIN,capmark,smin,smax,holes0,firsts[3];
static V occupied;
static U edgeMask[1024];
static inline void arc(State *s,unsigned a,unsigned c,unsigned d){
 s->slots[10*a+c]^=b(d);
 s->slots[10*c+d]^=b(a);
 s->slots[10*d+a]^=b(c);
}
static inline void put(State *s,int h,int rev){
 unsigned *q=ABC[h+rev*120];arc(s,q[0],q[1],q[2]);
}
static inline int signmask(int a,int c,int d){return !(((a>c)+(a>d)+(c>d))&1);}
static void accept(int z,U present,int budget){
 int s=65-z;
 if(s<smin||s>smax||45-pc(present)+holes0!=s)return;
 extra[8]++;
 V uses=occupied|present;
 for(int k=0;k<3;k++)if(!req(owner[k],uses,s-holes0))return;
 extra[9]++;
 int val[78]={0},odd=0,d3=0;
 for(int h=0;h<z;h++)EACH(f,faceEdge[F[h]])val[iv(f)]++;
 int bb[13]={0},oo[13]={0},n3[13]={0};
 for(int h=0;h<78;h++){
  int x=val[h];
  if(x==0){each(v,edges[h])bb[ix(v)]++;continue;}
  if(x<3||x>11)return;
  if(x&1){
   odd++;d3+=x==3;
   each(v,edges[h]){oo[ix(v)]++;n3[ix(v)]+=x==3;}
  }
 }
 if(odd>4*(z-goal)||d3>2*(z-goal))return;
 int cost=0,even=0;
 for(int k=0;k<13;k++){
  if(bb[k]>6)return;
  if(!oo[k])even++;
  int t=(n3[k]+1)/2,w=(oo[k]+3)/4;cost+=t>w?t:w;
 }
 if(cost>2*(z-goal)||even<13-2*(z-goal))return;
 extra[10]++;
 id=serial;screen(z,10);
}
static void fill(State *s,int z,U present,int nBad,int oldLeft){
 int r=65-smin-z,holes=45-pc(present),cold=holes+holes0-smin;
 int u=65-goal-smin-nBad;
 int m=pcV(s->open),interior=2*r-m/2;
 steps[z-numF]++;
 if(u<0||m>4*r||cold<0||cold>interior||(cold>smax-smin&&interior<3)||oldLeft>3*r+u)return;
 if(!m){accept(z,present,u);return;}
 int best=99,at=-1;unsigned choices=0;
 EACH(t,s->open){
  int i=iv(t);unsigned *w=ABC[i+(s->pos&B(i)?0:120)];
  int a=w[0],c=w[1],d=w[2];
  unsigned q=s->slots[10*a+c]&s->slots[10*c+d]&s->slots[10*d+a];
  if(!q)return;
  if(pc(q)<best){choices=q;best=pc(q);at=i;}
 }
 int sgn=(s->pos&B(at))==0;
 unsigned *w=ABC[at+sgn*120];int a=w[0],c=w[1],d=w[2];
 unsigned x=tris[at];
 each(v,choices){
  int k=ix(v);unsigned h=x|b(k);U p=present|edgeMask[h];if(pc(p)>45+holes0-smin)continue;
  int i=tidx[h^b(d)],j=tidx[h^b(a)],l=tidx[h^b(c)];
  V touch=B(at)|B(i)|B(j)|B(l);
  int bd=pcV(fullB&touch);
  int nb=nBad+!!((touch&L0)&&(touch&L1));
  if(nb>65-smin-goal)continue;
  V next=s->open^touch;
  if(pcV(next)>4*(r-1))continue;
  State h0=*s;
  h0.open=next;
  h0.pos=(s->pos&~touch)|(B(i)*signmask(a,c,k))|(B(j)*signmask(c,d,k))|(B(l)*signmask(d,a,k));
  arc(&h0,c,a,d);arc(&h0,a,c,k);arc(&h0,c,d,k);arc(&h0,d,a,k);
  F[z]=h;
  fill(&h0,z+1,p,nb,oldLeft-bd);
 }
}
static void deep(Choice *a,Choice *c,Choice *d,int l,int h){
 int i=a->root-10,j=c->root-10,k=d->root-10;
 V conflict=clashes(a,c)|clashes(a,d)|clashes(c,d);
 int nBad=pcV(conflict);
 if(nBad>2)return;
 if(nBad&&h>=61-goal)h=60-goal;
#ifdef CUTS
 int cuts=cutfilter(a,c,d,nBad);
 if(!cuts)return;
 if(cuts==1&&h>=61-goal)h=60-goal;
#endif
 if(l>h)return;
 extra[0]++;
 V t=a->tri^c->tri^d->tri;
 int n=nf+a->ncell+c->ncell+d->ncell,R=65-l-n;
 if(pcV(t)>3*R+65-goal-l-nBad)return;
 V alltri=a->tri|c->tri|d->tri,doubles=alltri^t;
 V forbid=a->forbid|c->forbid|d->forbid|doubles;
 U present=a->edges|c->edges|d->edges;
 int miss=36-a->d-c->d-d->d;
 int cold=45-pc(present)+miss-l;
 int I=2*R-pcV(t)/2;
 if(cold>h-l&&I<3)return;
 extra[1]++;
 /* Costs on the old edges which are incident to all their triangles already. */
 U shut=0;each(e,present)if(!(te[ix(e)]&t))shut|=one(e);
 each(e,shut)forbid|=te[ix(e)];
 if(forbid&t)return;
 extra[2]++;
 State S;for(int u=0;u<100;u++)S.slots[u]=1023;
 S.open=t;
 S.pos=(a->positive|(a->pos[j]^c->pos[i]?c->tri^c->positive:c->positive)|(a->pos[k]^d->pos[i]?d->tri^d->positive:d->positive))&t;
 EACH(x,forbid){int u=iv(x);put(&S,u,0);put(&S,u,1);}
 EACH(x,t){int u=iv(x);put(&S,u,!(x&-x&S.pos));}
 /* slots along a directed edge ab allow any vertex except a,b themselves */
 for(int x=0;x<10;x++)for(int y=0;y<10;y++)S.slots[10*x+y]&=1023^b(x)^b(y);
 for(int u=0;u<3;u++){owner[u]=u==0?a:u==1?c:d;}
 smin=l;smax=h;holes0=miss;occupied=a->used|c->used|d->used;
 L1=(a->plus|(a->alt[j]^c->alt[i]?c->tri^c->plus:c->plus)|(a->alt[k]^d->alt[i]?d->tri^d->plus:d->plus))&t;
 L0=t^L1;fullB=t;numF=n;
 int z=0;
 for(int w=0;w<nf;w++)F[z++]=oc[w];
 for(int u=0;u<3;u++)for(int q=0;q<owner[u]->ncell;q++)F[z++]=owner[u]->cells[q];
 assert(z==n);
 fill(&S,z,present,nBad,pcV(t));
}
static void setup(void){
 init();use_init();K=goal/2;
 for(int j=0;j<120;j++){
  int f=tris[j],n=0;
  each(v,f){ABC[j][n++]=ix(v);vtri[ix(v)]|=B(j);}
  for(int r=0;r<3;r++)ABC[j+120][r]=ABC[j][2-r];
  each(e,edgeOrd[j])te[ix(e)]|=B(j);
 }
 for(int f=0;f<1024;f++)edgeMask[f]=(U)faceEdge[f];
}
int main(int argc,char **argv){
 assert(argc>=7);slo=atoi(argv[1]);shi=atoi(argv[2]);goal=atoi(argv[6]);if(!goal)goal=54;quiet=0;
 assert(shi==61-goal&&slo==shi-1);
 setup();
 if(argc>=9){part=atoi(argv[7]);parts=atoi(argv[8]);assert(part>=0&&part<parts);}
 readCases(atoi(argv[3]),atoi(argv[4]),atoi(argv[5]),0,1);
 for(int j=0;j<5;j++)fprintf(stderr,"%lld ",cnt[j]);fputc('\n',stderr);
 for(int j=0;j<12;j++)fprintf(stderr,"%lld ",extra[j]);fputc('\n',stderr);
 for(int j=0;j<30;j++)fprintf(stderr,"%lld ",steps[j]);fputc('\n',stderr);
#ifdef CUTS
 for(int j=0;j<3;j++)fprintf(stderr,"%llu ",cutoff[j]);fputc('\n',stderr);
#endif
 return 0;
}
