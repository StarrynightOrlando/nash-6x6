"""Generate the insertion code for two disjoint missing edges, with an endpoint
that restores the opposite missing edge. Assumes the Z-nonempty case excluded."""
from pathlib import Path
import subprocess as sp
p=Path('one.c').read_text()
a=p.index(' if(num3>16')
b=p.index(' int m0=0;',a)
p=p[:a]+''' if(num3>14||nodd>28)return;
 stats[1]++;
 Word exceed=0;
 for(int k=0;k<13;k++){
  int x=(deg3>>(4*k))&15,y=(odddeg>>(4*k))&15;
  if(x>4||y>8)return;
  if(x>2||y>4){if(exceed)return;exceed=1;}
 }
 stats[3]++;
''' +p[b:]
p=p.replace('assert(m0==64);','assert(m0==63);').replace('if(depth==7)','if(depth==8)')
a=p.index(' for(int i=0;i<54;i++){\n  for(int d=1')
b=p.index('\n}\nint main',a)
p=p[:a]+'''
 Word starm[4096]={0};int table[66];int m=0;
 for(int i=0;i<54;i++)loop(x,tet[i])loop(y,x&(x-1)){
  int e=bit(indexbit(x))|bit(indexbit(y));
  if(!starm[e])table[m++]=e;
  starm[e]|=bit(i);
 }
 assert(m==66);
 for(int j=0;j<m;j++){
  int e=table[j];Word A=starm[e];int r=bits(A);
  if(r>9)continue;
  int L=0;Word front=0;
  loop(k,A){int t=indexbit(k);L|=tet[t];front|=G[t];}
  assert(bits(L)==r+2);
  int a=e&-e,b=e^a;
  for(int sign=1;sign>=-1;sign-=2){
   loop(k,A)change(tet[indexbit(k)]^e,sign);
   if(r&1){change(e,-sign*r);change(a|4096,sign*r);change(b|4096,sign*r);}
   else{
    if(r==4){/* degree counts are unchanged */}
   }
   if(sign==1){
    if(r==9)testA(A,L);
    else step0(A,front&~A,A,L,r);
   }
  }
 }
''' +p[b:]
# change() assumes an odd increment. Use a general initializer, including r even
# and degree four spokes, to avoid depending on the intermediate lengths.
p=p.replace('static void run1(void){','''static inline void change0(int e,int z){
 int t=ln[e];ln[e]+=z;
 if(t==3){deg3-=st[e];num3--;}
 if(t+z==3){deg3+=st[e];num3++;}
 if(t&1){odddeg-=st[e];nodd--;}
 if((t+z)&1){odddeg+=st[e];nodd++;}
}
static void run1(void){''')
p=p.replace('''   if(r&1){change(e,-sign*r);change(a|4096,sign*r);change(b|4096,sign*r);}
   else{
    if(r==4){/* degree counts are unchanged */}
   }''','''   change0(e,-sign*r);change0(a|4096,sign*r);change0(b|4096,sign*r);
   loop(v,L^e)change0(4096|bit(indexbit(v)),4*sign);''')
Path('tmp/unicycle.c').write_text(p.replace('#include "../../tmp/s13.c"','#include "../../../tmp/s13.c"'))
sp.run(['../../tmp/cc/ziglang/zig.exe','cc','-O3','-UNDEBUG','-o','tmp/unicycle.exe','tmp/unicycle.c'],check=True)
