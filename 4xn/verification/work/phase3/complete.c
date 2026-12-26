/* Disjoint choices of the missing graph, then complete each oriented sphere.
   Used as a replacement continuation in corefill.c. */
typedef struct {U mask;int cost;} Pair;
static U neighE[10],required,absent;
static V currentForbidden;
static int targetN,remStart[10],limits[10],needed[10],nNew[1024],levmax;
static long long loops[20];
static U allowMask[10];
static int costslot[1024][10];
static unsigned ids4[1024][4];
static V bd4[1024],rootOpen;
static U add3[120];
static unsigned char v4[120][3];
static int xknown[10];
static U counted[10];
static U cands[45];
static U wantedM;
static int nSeen;
static inline U addGaps(V a){
 U x=0;EACH(y,a)x+=add3[iv(y)];return x;
}
#define H23 0x020820820820820ULL
static U hlow,hmask;
static int vused[13],vocc[10];
static int valid3(int s){
 extra[5]++;
 /* Bound the valences at all present edges by their current number of
    known triples, and later by the computed number of missing triples. */
 return 1;
}
static void searchG(State *s,int z,int nBad,int oldLeft,U debt,int allowance){
 int r=targetN-z,u=targetN-goal-nBad;
 int m=pcV(s->open),interior=2*r-m/2;
 steps[z-numF]++;
 if(u<0||m>4*r||oldLeft>3*r+u)return;
 if(!m){
  if(!r&&!debt)accept(z,required,u);
  return;
 }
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
  int k=ix(v);unsigned h=x|b(k);
  V touch=bd4[h],nw=touch&~s->open;
  if(pcV(nw)>interior)continue;
  U gaps=debt-addGaps(nw);
  if(gaps&hmask)continue;
  int i=tidx[h^b(d)],j=tidx[h^b(a)],l=tidx[h^b(c)];
  int bd=pcV(fullB&touch);
  int nb=nBad+!!((touch&L0)&&(touch&L1));
  if(nb>targetN-goal)continue;
  State h0=*s;
  h0.open=s->open^touch;
  h0.pos=(s->pos&~touch)|(B(i)*signmask(a,c,k))|(B(j)*signmask(c,d,k))|(B(l)*signmask(d,a,k));
  arc(&h0,c,a,d);arc(&h0,a,c,k);arc(&h0,c,d,k);arc(&h0,d,a,k);
  /* Whenever a vertex has exhausted its triangle count, remaining
     triangles there must be paired with an existing face. */
  if(nw){
   U affected=0;EACH(z0,nw)affected|=tris[iv(z0)];
   each(v0,affected){
    int q=ix(v0);
    if((gaps>>(6*q))&63)continue;
    for(int y=0;y<10;y++)if(q!=y){
     int e=eidx[b(q)|b(y)];V use=te[e]&h0.open;
     unsigned retain=0;EACH(tt,use)retain|=tris[iv(tt)]^edges[e];
     h0.slots[10*q+y]&=retain;h0.slots[10*y+q]&=retain;
    }
   }
  }
  F[z]=h;
  searchG(&h0,z+1,nb,oldLeft-bd,gaps,allowance);
 }
}
static V blockedF,knownF;
static int Rroot,nfull,clsh;
static int isOK(V uses,int lim){
 for(int i=0;i<3;i++)if(!req(owner[i],uses,lim))return 0;
 return 1;
}
static void fixedG(State *st,U miss){
 int s=pc(miss)+holes0;
 required=(b(45)-1)^miss;
 int r=65-s-numF;int I=2*r-pcV(st->open)/2;
 if(I<0||r<0)return;
 loops[1]++;
 U fresh=required&~(U)occupied;
 if((fresh&&I<3)||pc(fresh)>I)return;
 if(!isOK(occupied|required,s-holes0))return;
 loops[2]++;
 U debt=0;V forbid=blockedF;
 each(z,miss)forbid|=te[ix(z)];
 for(int v=0;v<10;v++){
  int d=pc(neighE[v]&required)+xknown[v];
  if(d<6)return;
  int need=3*d-6-remStart[v];
  if(need<0||need>I)return;
  if((fresh&neighE[v])&&need<3)return;
  if(!need)forbid|=vtri[v]&~st->open;
  debt|=(U)need<<(6*v);
 }
 loops[3]++;
 State S=*st;
 EACH(x,forbid&~blockedF){int u=iv(x);put(&S,u,0);put(&S,u,1);}
 for(int j=0;j<10;j++)if(!((debt>>(6*j))&63)){
  /* A triangle containing j can be the fourth corner of a prescribed
     old boundary triangle only when it is already open. */
  (void)j;
 }
 targetN=65-s;
 loops[4]++;searchG(&S,numF,clsh,pcV(st->open),debt,0);
}
static void setsG(State *st,U domain,U miss,int size){
 if(!size){loops[0]++;fixedG(st,miss);return;}
 while(pc(domain)>=size){
  U v=one(domain);domain^=v;setsG(st,domain,miss|v,size-1);
 }
}
static void prepareG(State *S,U present,int nBad,V forbid,V known,int l,int h){
 clsh=nBad;blockedF=forbid;knownF=known;
 for(int x=0;x<10;x++){
  U mask=0;for(int y=0;y<13;y++)if(y!=x&&occupied&B(eidx[b(x)|b(y)]))mask|=b(y);
  xknown[x]=pc(mask>>10);
  /* Count the distinct triangles at x in the three stars. */
  U *seen=counted;memset(seen,0,10*sizeof(U));int count=0;
  unsigned short t0[13]={0};
  for(unsigned j=0;j<numF;j++)if(F[j]&b(x)){
   unsigned f=F[j]^b(x);
   each(v,f)t0[ix(v)]|=f^b(ix(v));
  }
  for(int j=0;j<13;j++)count+=pc(t0[j]);
  assert(count%2==0);remStart[x]=count/2;
 }
 U domain=(b(45)-1)^present;
 for(int s=l;s<=h;s++)setsG(S,domain,0,s-holes0);
}
static void initG(void){
 for(int v=0;v<10;v++){
  hlow|=b(6*v);hmask|=b(6*v+5);
  for(int j=0;j<10;j++)if(v!=j)neighE[v]|=b(eidx[b(v)|b(j)]);
 }
 for(int f=0;f<1024;f++){
  if(pc(f)==3)each(v,f)add3[tidx[f]]|=b(ix(v)*6);
  if(pc(f)==4)each(v,f)bd4[f]|=B(tidx[f^one(v)]);
 }
}
