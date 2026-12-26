/* Rank-three screening of three prescribed full-projection stars.
   Signs at triangles containing a root are fixed by the projected cycles.
   Signs opposite a root flip only at a singleton omission there.
   A conflict identifies assumptions that need to be changed. */
#include <stdint.h>
static int chx[8192],gp3[6500][6],pn3,pi3[78][13],signs3[287],fNum;
static unsigned rootSets[65],Csel[3],posCut[78],negCut[78],plane[78],tog[287][3],masks3[287],allBit3[8192][4],face3[72][4],sources[65],spoke3[65],ttl[65];
static uint64_t cause[287],why3,offs[65],gStats[20];
static unsigned long long probes;
static int sorted3(int a,int c,int d){return chx[b(a)|b(c)|b(d)]*(1-2*(((a>c)+(a>d)+(c>d))&1));}
static void init3(void){
 int n=0;for(int f=0;f<8192;f++)if(pc(f)==3){chx[f]=++n;masks3[n]=f;}assert(n==286);
 for(int j=0;j<78;j++){
  int e=edges[j];plane[j]=e;
  for(int x=0;x<13;x++)if(!(b(x)&e))pi3[j][x]=sorted3(ix(e),ix(e&(e-1)),x);
 }
 for(int f=0;f<8192;f++)if(pc(f)==4){int j=0;each(v,f)allBit3[f][j++]=f^b(ix(v));}
 for(int x=0;x<13;x++)for(int a=0;a<13;a++)if(a!=x)
  for(int c=a+1;c<13;c++)if(c!=x)for(int d=c+1;d<13;d++)if(d!=x)
   for(int e=d+1;e<13;e++)if(e!=x){
    int *p=gp3[pn3++];
    p[0]=sorted3(x,a,c);p[1]=sorted3(x,d,e);
    p[2]=-sorted3(x,a,d);p[3]=sorted3(x,c,e);
    p[4]=sorted3(x,a,e);p[5]=sorted3(x,c,d);
   }
 assert(pn3==6435);
}
static inline int value3(int t){return t<0?-signs3[-t]:signs3[t];}
static inline int put3(int t,int z,U label){
 if(t<0){t=-t;z=-z;}assert(t>0&&z);
 if(signs3[t]){
  if(signs3[t]==z)return 0;
  why3=label|cause[t];return -1;
 }
 signs3[t]=z;cause[t]=label;return 1;
}
static inline U dependencies(int p,unsigned f){
 U w=0;each(x,f&~plane[p])w|=cause[abs(pi3[p][ix(x)])];return w;
}
static int check3(U flipped){
 gStats[0]++;why3=0;
 memset(signs3,0,sizeof signs3);
 for(int j=0;j<fNum;j++){
  int h=ttl[j],f=rootSets[j];
  for(int k=0;k<4;k++){
   unsigned t=allBit3[f][k];
   int i=chx[t];U cost=t<1024?offs[j]:0;
   int sig=h^(k&1)^!!(cost&flipped);
   if(put3(i,1-2*sig,cost)<0)return 0;
  }
 }
 gStats[1]++;
 int change=1;
 while(change){
  change=0;
  /* A marked positive circuit, or a circuit with the lone root reversed,
     must see both signs at each two-vector plane. */
  for(int p=0;p<78;p++){
   unsigned P=0,N=0;
   for(int v=0;v<13;v++){int z=value3(pi3[p][v]);if(z>0)P|=b(v);else if(z<0)N|=b(v);}
   if(pc(P|N)<2)continue;
   for(int j=0;j<fNum;j++){
    unsigned f=rootSets[j],g=f&~plane[p];
    unsigned a=0;if(flipped&offs[j])a=spoke3[j]&g;
    unsigned plus=(g&P)^(a&(P|N)),minus=(g&N)^(a&(P|N));
    if(plus&&minus)continue;
    unsigned h=g&~(P|N);
    if(!h){why3=dependencies(p,g)|offs[j];return 0;}
    if(h&(h-1))continue;
    U z=dependencies(p,g^h)|offs[j];
    int sig=plus?-1:1;
    if(a&h)sig=-sig;
    int x=ix(h);int t=put3(pi3[p][x],sig,z);
    if(t<0)return 0;
    if(t){change=1;if(sig>0)P|=h;else N|=h;}
   }
  }
  gStats[2]++;
  for(int j=0;j<pn3;j++){
   int *z=gp3[j],pol=0,un=0,u=0,free=0;
   for(int h=0;h<6;h+=2){
    int x=value3(z[h]),y=value3(z[h+1]);
    if(x&&y){
     if(pol&&pol!=x*y){un=2;break;}
     pol=x*y;
    }else{
     if(++un>=2)break;
     u=x?z[h+1]:z[h];free=x+y;
    }
   }
   if(un==0||(un==1&&free)){
    U v=0;
    for(int k=0;k<6;k++){int i=abs(z[k]);if(signs3[i])v|=cause[i];}
    if(!un){why3=v;return 0;}
    int s=put3(u,-pol*free,v);if(s<0)return 0;
    if(s)change=1;
   }
  }
  gStats[3]++;
 }
 return 1;
}
static int candidates3(U flips,U fixed,unsigned used,int budget){
 if(check3(flips))return 1;
 if(!budget)return 0;
 U choices=why3&~fixed;
 each(t,choices){
  int i=ix(t);U p=one(t);
  if(!(used&sources[i])&&candidates3(flips|p,fixed|p,used|sources[i],budget-1))return 1;
  fixed|=p;
 }
 return 0;
}
static int filter3(Choice *a,Choice *c,Choice *d,int budget){
 Choice *items[3]={a,c,d};
 int seen[40]={0};fNum=0;
 for(int k=0;k<3;k++){
  Choice *y=items[k];int i=a->root-10,j=y->root-10;
  int phase=k?a->pos[j]^y->pos[i]^a->alt[j]^y->alt[i]:0;
  for(int h=0;h<y->nt;h++){
   unsigned f=y->tets[h];int m=pc(f>>10)>1;
   if(m){
    int e=0;while(e<nf&&oc[e]!=f)e++;
    assert(e<nf);if(seen[e]++)continue;
   }
   assert(fNum<64);
   rootSets[fNum]=f;spoke3[fNum]=b(y->root);
   offs[fNum]=m?0:b(fNum);
   ttl[fNum]=phase^y->orient[h]^y->bip[h];
   sources[fNum]=b(k);
   fNum++;
  }
 }
 return candidates3(0,0,0,budget);
}
