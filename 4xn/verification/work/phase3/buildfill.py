"""Build the more constrained filling program from the phase3 libraries."""
from pathlib import Path
import subprocess as sp
p=Path('corefill.c').read_text()
a=p.index('static void fill(');b=p.index('static void deep(',a)
p=p[:a]+'\n#include "../complete.c"\n'+p[b:]
p=p.replace('#include "corecheck.c"','#include "../corecheck.c"').replace(' fill(&S,z,present,nBad,pcV(t));',' prepareG(&S,present,nBad,forbid,alltri,l,h);').replace(' setup();',' setup();initG();')
p=p.replace(' for(int j=0;j<30;j++)fprintf(stderr,"%lld ",steps[j]);',r''' for(int j=0;j<5;j++)fprintf(stderr,"%lld ",loops[j]);fputc('\n',stderr);
 for(int j=0;j<30;j++)fprintf(stderr,"%lld ",steps[j]);''')
Path('tmp/fillg.c').write_text(p)
sp.run(['../../tmp/cc/ziglang/zig.exe','cc','-O3','-UNDEBUG','-o','tmp/fillg.exe','tmp/fillg.c','tmp/s13l54.c'],check=True)
