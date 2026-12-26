"""All 13-point candidate trees obtained by inserting the centre of a star
of at least two missing edges. The 12-point remainder is complete."""
from pathlib import Path
import subprocess as sp
p=Path('one.c').read_text()
a=p.index(' if(num3>16')
b=p.index(' int m0=0;',a)
p=p[:a]+''' int s=12-bits(labels);
 if(num3>2*(9-s)||nodd>4*(9-s))return;
 stats[1]++;
''' +p[b:]
p=p.replace('assert(m0==64);','assert(m0==65-s);')
p=p.replace('if(depth==7)testA(A|bit(i),labels|v);','if(depth>=3)testA(A|bit(i),labels|v);')
p=p.replace('else step0(A|bit(i)','if(depth<6)step0(A|bit(i)')
Path('tmp/trees.c').write_text(p.replace('#include "../../tmp/s13.c"','#include "../../../tmp/s13.c"'))
sp.run(['../../tmp/cc/ziglang/zig.exe','cc','-O3','-UNDEBUG','-o','tmp/trees.exe','tmp/trees.c'],check=True)
