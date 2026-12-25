/* Enumerate all potential sets of 2*k positive circuits. Read screen outputs. */
#define main screen_main
#include "screen.c"
#undef main
int vtx[2048][4],tr[11][11][11],gp[2310][6],pi[55][11],pnum;
int coef[48][4],walk[48][4],ngp;
long long stats[8];
static inline int value(int *a,int t){return t>0?a[t]:(t<0?-a[-t]:0);}
static inline int put(int *a,int t,int b){
 if(t<0){t=-t;b=-b;}
 if(!t||a[t]==-b)return -1;
 if(a[t])return 0;
 a[t]=b;return 1;
}
void setup(){
 int t=0;
 for(int a=0;a<11;a++)for(int b=a+1;b<11;b++)for(int c=b+1;c<11;c++){
  ++t;
  tr[a][b][c]=tr[b][c][a]=tr[c][a][b]=t;
  tr[b][a][c]=tr[a][c][b]=tr[c][b][a]=-t;
 }
 for(int x=0;x<11;x++)for(int a=0;a<11;a++)if(a!=x)for(int b=a+1;b<11;b++)if(b!=x)
 for(int c=b+1;c<11;c++)if(c!=x)for(int d=c+1;d<11;d++)if(d!=x){
  int *z=gp[ngp++];
  z[0]=tr[x][a][b];z[1]=tr[x][c][d];z[2]=-tr[x][a][c];z[3]=tr[x][b][d];z[4]=tr[x][a][d];z[5]=tr[x][b][c];
 }
 for(int a=0;a<11;a++)for(int b=a+1;b<11;b++){
  for(int c=0;c<11;c++)pi[pnum][c]=tr[a][b][c];
  pnum++;
 }
 for(int i=0;i<2048;i++)if(pc(i)==4){
  int j=0;EACH(w,i)vtx[i][j++]=low(w);
 }
}
int propagate(int *s,U A){
 int changed=1;
 while(changed){
  changed=0;
  /* Every plane through two Gale vectors must see both signs on each selected facet. */
  for(int p=0;p<pnum;p++){
   int *r=pi[p];
   EACH(w,A){
    int *v=vtx[F[low(w)]],pos=0,neg=0,nu=0,last=0;
    for(int j=0;j<4;j++){
     int t=r[v[j]];
     if(!t)continue;
     int z=value(s,t);
     if(z>0)pos=1;
     else if(z<0)neg=1;
     else{nu++;last=t;}
    }
    if(pos&&neg)continue;
    if(nu==0)return 0;
    if(nu==1){put(s,last,neg?1:-1);changed=1;}
   }
  }
  for(int j=0;j<ngp;j++){
   int *z=gp[j],pol=0,nu=0,last=0,free=0;
   for(int h=0;h<6;h+=2){
    int x=value(s,z[h]),y=value(s,z[h+1]);
    if(x*y){
     if(pol&&pol!=x*y){nu=3;break;}
     pol=x*y;
    }else{
     nu++;last=x?z[h+1]:z[h];free=x+y;
    }
   }
   if(!nu)return 0;
   if(nu==1&&free){put(s,last,-pol*free);changed=1;}
  }
 }
 return 1;
}
void orient(U A,U left,int *s,int first){
 if(!left){
  stats[2]++;
  if(!propagate(s,A))return;
  stats[3]++;
  printf("%d %d %llu",src,id,(unsigned long long)A);
  for(int i=0;i<n;i++)printf(" %d",F[i]);
  putchar(' ');
  for(int i=1;i<=165;i++)putchar("-?+"[s[i]+1]);
  puts("");return;
 }
 for(int pol=1;pol>=(first?1:-1);pol-=2){
  int t[166];memcpy(t,s,sizeof t);
  U stack=ONE(left),rem=left^stack;
  put(t,coef[low(stack)][0],pol);
  while(stack){
   int i=low(stack);stack^=B(i);
   int q=0;
   for(int j=0;j<4&&!q;j++)q=value(t,coef[i][j]);
   if(!q)abort();
   for(int j=0;j<4;j++)if(put(t,coef[i][j],q)<0)return;
   stack|=nb[i]&rem;rem&=~nb[i];
  }
  orient(A,rem,t,0);
 }
}
void extra(U A,U choices,int count){
 if(!count){
  stats[1]++;
  int s[166]={0};orient(A,A,s,1);return;
 }
 while(pc(choices)>=count){
  U x=ONE(choices);choices^=x;extra(A^x,choices,count-1);
 }
}
void rec(U A,U fixed){
 int b=pc(A)-2*K;
 U used=0,branch=0;
 for(int h=0;h<nt;h++){
  U w=odd[h];
  if((A&w)!=w)continue;
  w&=~fixed;
  if(!w)return;
  if(!branch||pc(branch)>pc(w))branch=w;
  if(!(w&used)){used|=w;if(--b<0)return;}
 }
 if(!branch){
  U remain=A;
  while(remain){
   U p=ONE(remain),q=0,front=p;remain^=p;
   int prev[48],t=0;prev[low(p)]=-1;
   while(front){
    U nxt=0;
    EACH(it,front){
     int i=low(it);U w=nb[i]&A,bad=w&((t&1)?q:p);
     if(bad){
      int j=low(bad);
      for(int a=i;a!=-1;a=prev[a])branch|=B(a);
      U z=0;
      while(!(branch&B(j))){z|=B(j);j=prev[j];}
      for(int a=prev[j];a!=-1;a=prev[a])branch^=B(a);
      branch=(branch|z)&~fixed;
      goto split;
     }
     w&=remain;remain^=w;nxt|=w;
     EACH(h,w)prev[low(h)]=i;
    }
    if(++t&1)q|=nxt;else p|=nxt;
    front=nxt;
   }
  }
  extra(A,A&~fixed,pc(A)-2*K);return;
 }
 split:
 if(pc(A)<=2*K)return;
 EACH(w,branch){rec(A^ONE(w),fixed);fixed|=ONE(w);}
}
void test(){
 stats[0]++;
 for(int i=0;i<n;i++){
  nb[i]=0;
  int *v=vtx[F[i]];
  for(int j=0;j<4;j++){
   int a[3],k=0;
   for(int h=0;h<4;h++)if(h!=j)a[k++]=v[h];
   coef[i][j]=(j%2?-1:1)*tr[a[0]][a[1]][a[2]];
  }
  for(int j=0;j<i;j++)if(pc(F[i]&F[j])==3){nb[i]|=B(j);nb[j]|=B(i);}
 }
 nt=0;
 for(int i=0;i<11;i++)for(int j=0;j<i;j++){
  U mask=B(i)|B(j),w=0;
  for(int h=0;h<n;h++)if((F[h]&mask)==mask)w|=B(h);
  if(pc(w)%2){int x=nt++;while(x&&pc(odd[x-1])>pc(w)){odd[x]=odd[x-1];x--;}odd[x]=w;}
 }
 rec(B(n)-1,0);
}
int main(int argc,char **argv){
 setup();K=atoi(argv[1]);
 char line[1024];
 while(fgets(line,sizeof line,stdin)){
  char *e=line;
  src=strtol(e,&e,10);id=strtol(e,&e,10);n=0;
  while(1){int f=strtol(e,&e,10);if(!f)break;F[n++]=f;}
  if(n>=2*K)test();
 }
 fprintf(stderr,"input %lld sets %lld orientations %lld survive %lld\n",stats[0],stats[1],stats[2],stats[3]);
 return 0;
}
