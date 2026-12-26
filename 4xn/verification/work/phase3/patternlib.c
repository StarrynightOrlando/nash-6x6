#define main standalone_main
#include "pattern.c"
#undef main
void start(int s,int l,int h){source=s;lowS=l;highS=h;n=54-source;init_patterns();}
void collect(int row,const unsigned *arr){
 id=row;memcpy(F,arr,n*sizeof(unsigned));total++;work();
}
void summary(void){
 fprintf(stderr,"%lld %d",total,nodes);
 for(int j=0;j<5;j++)fprintf(stderr," %lld",visit[j]);
 for(int s=lowS;s<=highS;s++)for(int j=0;j<6;j++)fprintf(stderr," %lld",cnt[s][j]);
}
