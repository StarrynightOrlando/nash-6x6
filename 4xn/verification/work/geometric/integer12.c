/* Independent integer-interval support verification. No floating point.
   Arguments: path to bases.txt, then points0 ... points11 in order.
   Build with Clang C23 (Zig cc with -std=c2x works), assertions ON.
   Prints only unresolved IDs on stdout. See Section 16 of FourRow.pdf for the 1536/S bound. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <assert.h>
#include <string.h>
#ifdef NDEBUG
#error Run with assertions enabled
#endif
typedef signed _BitInt(256) Z;
typedef int64_t I;
typedef __int128 W;
#define CAP 556144
#define S (((I)1)<<60)
static unsigned short F[CAP][54];
static unsigned char done[CAP];
static int n=0,fails=0;
static inline W parse(char **p){
  while(**p==' ' || **p=='[' || **p==',' || **p==']' || **p==':') (*p)++;
  int neg=(**p=='-');if(neg) (*p)++;
  W a=0;
  assert(**p>='0'&&**p<='9');
  do {
    a=10*a+*(*p)++-'0';assert(a<((W)1<<85));
  }while(**p>='0'&&**p<='9');
  return neg?-a:a;
}
static inline I coord(char **p) {
  W a=parse(p),b=1;
  if(**p=='/'){(*p)++;b=parse(p);}
  assert(b>0&&a>=-b&&a<=b);
  if(b<((W)1<<66))return (I)((a*S)/b);
  return (I)(((Z)a*S)/b);
}
static inline Z det3(I*a,I*b,I*c,int i,int j,int k){
  W d1=(W)b[i]*c[j]-(W)b[j]*c[i];
  W d2=(W)b[j]*c[k]-(W)b[k]*c[j];
  W d3=(W)b[k]*c[i]-(W)b[i]*c[k];
  return (Z)d1*a[k]+(Z)d2*a[i]+(Z)d3*a[j];
}
static int verify(I x[12][4],unsigned short *f){
  for(int r=0;r<54;r++){
    int fg=f[r],u[4],m=0;
    for(int v=0;v<12;v++) if(fg>>v&1) u[m++]=v;
    assert(m==4);
    I t[3][4];
    for(int i=0;i<3;i++)for(int j=0;j<4;j++)t[i][j]=x[u[i+1]][j]-x[u[0]][j];
    Z h[4];
    for(int j=0;j<4;j++){
      Z s=det3(t[0],t[1],t[2],(j+1)&3,(j+2)&3,(j+3)&3);
      h[j]=(j&1)?-s:s;
    }
    int side=0;
    for(int i=0;i<12;i++)if(!(fg>>i&1)){
      Z v=0;
      for(int j=0;j<4;j++)v+=h[j]*(x[i][j]-x[u[0]][j]);
      const Z safe=((Z)1536)<<180;
      if(v>=-safe&&v<=safe)return 0;
      int sign=v>0 ? 1:-1;
      assert(!side||side==sign);
      side=sign;
    }
  }
  return 1;
}
int main(int argc,char **argv){
  assert(argc==14);
  FILE *g=fopen(argv[1],"r");assert(g);
  char line[8192];
  int tot=0;
  while(fgets(line,sizeof line,g)){
    assert(strchr(line,'\n'));
    char *p=line;int id=(int)parse(&p);
    assert(id>=0&&id<CAP&&!F[id][0]);
    for(int j=0;j<54;j++){
      int f=(int)parse(&p);
      assert(0<f&&f<4096&&__builtin_popcount(f)==4);
      for(int k=0;k<j;k++)assert(F[id][k]!=f);
      F[id][j]=(unsigned short)f;
    }
    assert(*p=='\n');tot++;
  }
  fclose(g);
  assert(tot==556062);
  for(int f=2;f<argc;f++){
    FILE *pnt=fopen(argv[f],"r");assert(pnt);
    while(fgets(line,sizeof line,pnt)){
      assert(strchr(line,'\n'));
      char *p=line;int id=(int)parse(&p);
      assert(id>=0&&id<CAP&&F[id][0]&&!done[id]&&id!=374225);
      I x[12][4];
      for(int i=0;i<12;i++)for(int j=0;j<4;j++)x[i][j]=coord(&p);
      assert(*p==']'&&p[1]==']'&&p[2]=='\n');
      if(!verify(x,F[id])){printf("%d\n",id);fails++;}
      n++;done[id]=1;
    }
    fclose(pnt);
    fprintf(stderr,"tested %d uncertain %d\n",n,fails);
  }
  assert(n==556061&&F[374225][0]);
  fprintf(stderr,"complete %d certified %d pending %d\n",n,n-fails,fails);
  return 0;
}
