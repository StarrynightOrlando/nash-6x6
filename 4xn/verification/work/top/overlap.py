"""N=56, s=3: a universal projected-full vertex restoring two edges.
Use the shorter 11-point list, insert one vertex of degree 10, and
glue the two restoring cycles at one base tetrahedron."""
from pathlib import Path
import subprocess as sp
p=Path('twostep.c').read_text()
a=p.index('static void check')
d=p.index(' unsigned B[53]',a)
p=p[:a]+'''extern void use_init(void);extern void screen(int,int);extern int id,F[72];
static U all12;
static long long more[3];
static void check(U A){
 cnt[0]++;
''' +p[d:]
a=p.index(' for(int k=0;k<2;k++)each')
b=p.index('static void update',a)
p=p[:a]+r'''
 U h[66]={0};unsigned support[66]={0};
 for(int i=0;i<53;i++)each(a,B[i])each(c,a&(a-1)){
  int k=pos[b(ix(a))+b(ix(c))];
  h[k]|=b(i);support[k]|=B[i];
 }
 for(int j=0;j<53;j++){
  int x=B[j]&-B[j];
  each(w,B[j]^x){
   int e=x+b(ix(w)),f=B[j]^e;
   if(length[e]+length[f]!=12 || !(length[e]%2))continue;
   if((support[pos[e]]|support[pos[f]])!=4095)continue;
   cnt[1]++;
   U vis=h[pos[e]]|h[pos[f]];
   assert(pc(vis)==11);
   int high=0;
   for(int k=0;k<66;k++){
    if(edges[k]==e||edges[k]==f)continue;
    int r=pc(vis&h[k]);
    high+=(length[edges[k]]+(r?2-r:0)==3);
    if(high>12)break;
   }
   if(high>12)continue;
   cnt[2]++;
   int m=0;
   each(v,all12^vis)F[m++]=B[ix(v)];
   each(v,h[pos[e]]^b(j))each(a,e)F[m++]=4096|(B[ix(v)]^b(ix(a)));
   each(v,h[pos[f]]^b(j))each(a,f)F[m++]=4096|(B[ix(v)]^b(ix(a)));
   assert(m==62);
   id=row;screen(m,10);
  }
 }
}
''' +p[b:]
p=p.replace('int bucket=','use_init();all12=b(53)-1;int bucket=')
Path('tmp/overlap.c').write_text(p)
sp.run(['../../tmp/cc/ziglang/zig.exe','cc','-O3','-UNDEBUG','-o','tmp/overlap.exe','tmp/overlap.c','tmp/s13lib.c'],check=True)
