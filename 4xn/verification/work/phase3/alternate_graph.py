"""Independent final graph check for the N=56 positive-projection branch."""
from pathlib import Path
import subprocess as sp
p=Path('../../code/alt_shell.c').read_text()
p=p[:p.index('static void patch(')]
p=p.replace('typedef uint64_t Bits;','typedef __uint128_t Bits;').replace("UINT64_C(1)","((Bits)1)").replace('#define sizeB(x) __builtin_popcountll(x)','#define sizeB(x) (__builtin_popcountll((Bits)(x))+__builtin_popcountll(((Bits)(x))>>64))')
p=p.replace('int k=__builtin_ctzll(*x);','int k=((uint64_t)*x)?__builtin_ctzll(*x):(64+__builtin_ctzll(*x>>64));')
p=p.replace('[44]','[66]').replace('[45]','[66]').replace('[55]','[78]').replace('[2048]','[8192]')
p=p.replace('n>=34&&n<=44','n>=56&&n<=65').replace('h=54;','h=77;').replace('n-34','n-56')
p+=r'''
int main(){
 int k=0;
 for(int f=0;f<8192;f++)if(sizeB(f)==2)edgekey[k++]=f;
 assert(k==78);
 for(int f=0;f<8192;f++)if(sizeB(f)==4){
  k=0;for(int j=0;j<78;j++)if((f&edgekey[j])==edgekey[j])pairs[f][k++]=j;
  assert(k==6);
 }
 source=13;
 char s[4096];
 while(fgets(s,sizeof s,stdin)){
  char *p=s;row=strtol(p,&p,10);n=0;
  while(1){
   long v=strtol(p,&p,10);if(!v)break;
   assert(v>0&&v<8192&&sizeB(v)==4&&n<65);
   cell[n++]=(int)v;
  }
  test();
 }
 fprintf(stderr,"%lld %lld\n",tests,good);return 0;
}
'''
Path('tmp/alt.c').write_text(p)
sp.run(['../../tmp/cc/ziglang/zig.exe','cc','-O3','-UNDEBUG','-o','tmp/alt.exe','tmp/alt.c'],check=True)
for nm in ['root0','root1','r2_1','r2_2','r2_3']:
 with open('tmp/'+nm+'.pass','rb') as f:
  x=sp.run(['tmp/alt.exe'],stdin=f,capture_output=True,check=True)
  print(nm,x.stderr.decode().strip(),x.stdout[:100],flush=True)
  assert not x.stdout
