"""Produce exact signed occurrence rows up to a row permutation, for D=10 only."""
from pathlib import Path
import itertools as it,subprocess,sys,collections,json
ROOT=Path(__file__).resolve().parents[2]
def ints(l):return list(map(int,l.split()))
def parse(line):
 x=line.split();u,p=int(x[1]),int(x[3])
 return u,p,[tuple(map(int,t.split(','))) for t in x[4:]]
def run(exe,txt):
    with txt.open('w',encoding='ascii',newline='\n') as f:
        for u in [4,6,8,10]:
            for p in range(0,u+1,2):
                r=subprocess.run([exe,str(u),str(p),'0','0','10000000'],capture_output=True)
                assert r.returncode in (0,1) and r.stderr.startswith(b'complete ')
                info=r.stderr.decode('ascii').split()
                assert int(info[8])==len(r.stdout.splitlines())
                print(' '.join(info),flush=True)
                f.write(r.stdout.decode('ascii').replace('\r',''))
def show(txt):
 for k,grp in it.groupby((parse(l) for l in txt.read_text().splitlines()),lambda x:(x[0],x[1])):
    U=list(grp)
    a=collections.Counter();b=collections.Counter();d=collections.Counter()
    for u,p,cols in U:
        x=collections.Counter(c.bit_count() for c,g in cols)
        z=x[0]+x[2];t=x[3]-len({c for c,g in cols if c.bit_count()==3})
        a[(x[0],x[2])]+=1;b[(z,t)]+=1;d[x[3]]+=1
    print(k,len(U),'low',dict(sorted(a.items())),'shared',sorted(b.items()),'light',sorted(d.items()))
if __name__=='__main__':
 path=Path(sys.argv[1]) if len(sys.argv)>1 else ROOT/'work/defect-all.txt'
 if len(sys.argv)>2:run(str(Path(sys.argv[2]).resolve()),path)
 show(path)
