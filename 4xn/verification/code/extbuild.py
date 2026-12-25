"""Specialize the odd-cycle and circuit code to 13 labels and 65 facets.
Generate separate sources to keep the primary 4x7 checker unchanged."""
from pathlib import Path
s=Path('code/screen.c').read_text().replace('uint64_t','__uint128_t').replace('1ULL<<','(U)1<<')
s=s.replace('#define pc __builtin_popcountll','#define pc(x) (__builtin_popcountll((U)(x)) + __builtin_popcountll(((U)(x))>>64))')
s=s.replace('#define low __builtin_ctzll','#define low(x) ((uint64_t)(x)?__builtin_ctzll((uint64_t)(x)):64+__builtin_ctzll(((U)(x))>>64))')
s=s[:s.index('int cmin')] + '''
int main(int argc,char **argv){
 src=13; K=atoi(argv[1]);
 for(int f=0;f<8192;f++)if(pc(f)==4){
  int s=0,q=0;
  EACH(x,f){
   tri[f][s++]=f^ONE(x);
   EACH(z,x^ONE(x))eo[f][q++]=ONE(x)|ONE(z);
  }
 }
 char line[1024];
 while(fgets(line,sizeof line,stdin)){
  char *e=line;
  id=strtol(e,&e,10);
  n=0;
  while(1){int a=strtol(e,&e,10);if(!a)break;F[n++]=a;}
  screen(n,10);
 }
 return 0;
}
'''
s=s.replace('[48]','[72]').replace('[60]','[80]').replace('[64]','[80]').replace('2048','8192')
Path('tmp/s13.c').write_text(s)
s=Path('code/orient.c').read_text().replace('"screen.c"','"s13.c"')
for a,b in [('[48]','[72]'),('[2048]','[8192]'),('2048','8192'),('[11]','[13]'),('[2310]','[6435]'),('<11','<13'),('[55]','[78]'),('[166]','[287]'),('<=165','<=286')]:s=s.replace(a,b)
s=s.replace('printf("%d %d %llu",src,id,(unsigned long long)A);','printf("%d %d %llu %llu",src,id,(unsigned long long)(A>>64),(unsigned long long)A);')
Path('tmp/o13.c').write_text(s)
