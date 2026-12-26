/* Strict-support filter for rational data whose coordinates are in [-1,1].
   Read integral numerators and denominators exactly within 53 bits.
   Never accept a determinant of magnitude <=1e-10. */
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>
#include <string.h>
static inline double minor(double *a,double *b,double *c,int i,int j,int k){
 return a[i]*(b[j]*c[k]-b[k]*c[j])+a[j]*(b[k]*c[i]-b[i]*c[k])+a[k]*(b[i]*c[j]-b[j]*c[i]);
}
static inline int64_t integer(char**s,int*hard){
 char *p=*s;int sign=1;
 while(*p!='-' && (*p<'0'||*p>'9')){assert(*p);p++;}
 if(*p=='-'){sign=-1;p++;}
 int64_t a=0;
 while(*p>='0'&&*p<='9'){
  if(a<900719925474099LL)a=10*a+*p-'0';else *hard=1;
  p++;
 }
 *s=p;return a*sign;
}
int main(int argc,char**argv){
 char line[12000];
 FILE *src=fopen(argv[1],"r"),*dst=fopen(argv[2],"w"),*ex=fopen(argv[3],"w");
 assert(src&&dst&&ex);
 int count=0,hard=0;
 while(fgets(line,sizeof line,src)){
  if(!strchr(line,':'))continue;
  double x[12][4];int trouble=0;char *p=line;int id=integer(&p,&trouble);
  for(int i=0;i<12;i++)for(int k=0;k<4;k++){
   int64_t a=integer(&p,&trouble),b=1;
   if(*p=='/'){p++;b=integer(&p,&trouble);}
   if(b<=0||llabs(a)>b)trouble=1;
   x[i][k]=(double)a/(double)b;
  }
  ++count;int F[495],nf=0;
  if(!trouble) for(int i=0;i<9;i++){
   double y[12][4];for(int j=0;j<12;j++)for(int k=0;k<4;k++)y[j][k]=x[j][k]-x[i][k];
   for(int a=i+1;a<10;a++)for(int b=a+1;b<11;b++)for(int c=b+1;c<12;c++){
    int mask=(1<<i)|(1<<a)|(1<<b)|(1<<c),side=0,ok=1;
    double h0=minor(y[a],y[b],y[c],1,2,3),h1=-minor(y[a],y[b],y[c],0,2,3);
    double h2=minor(y[a],y[b],y[c],0,1,3),h3=-minor(y[a],y[b],y[c],0,1,2);
    for(int q=0;q<12;q++)if(!(mask&(1<<q))){
     double z=h0*y[q][0]+h1*y[q][1]+h2*y[q][2]+h3*y[q][3];
     int t=(z>1e-10)-(z< -1e-10);
     if(!t||(side&&t!=side)){ok=0;break;}side=t;
    }
    if(ok)F[nf++]=mask;
   }
  }
  if(nf!=54){hard++;fputs(line,ex);}
  else{
   fprintf(dst,"%d",id);
   for(int h=0;h<nf;h++)fprintf(dst," %d",F[h]);
   fputc('\n',dst);
  }
 }
 fprintf(stderr,"count %d hard %d\n",count,hard);
 fclose(dst);fclose(src);fclose(ex);
}
