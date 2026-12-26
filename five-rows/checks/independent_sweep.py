"""Independent C17 enumeration using unrestricted first steps and no eviction.
Compute shards with --run A B. --compare checks an exact set of labeled tables.
Only for corroborating coverage; the main proof stages have separate executables.
"""
from pathlib import Path
import subprocess,sys,os,time,argparse,json,itertools
from concurrent.futures import ThreadPoolExecutor
root=Path(__file__).resolve().parents[1]
def launch(i):
    f=out/f'{i:02}.txt'
    h=logs/f'{i:02}.txt'
    if f.exists() or h.exists():raise FileExistsError('Refusing to overwrite an existing computation '+str(f))
    cmd=[str(exe),str(atlas),str(i),str(PARTS)]
    print(i,'starting',cmd,flush=True)
    t0=time.monotonic()
    with src.open('rb') as srcf,h.open('wb') as err,f.open('wb') as dst:
        r=subprocess.run(cmd,cwd=root,stdin=srcf,stdout=dst,stderr=err,
            creationflags=(0x08004000 if arg.below_normal else 0x08000040) if os.name=='nt' else 0)
    if r.returncode:raise RuntimeError(('independent sweep failure',i,r.returncode,h))
    check(i)
    print(i,'verified',round(time.monotonic()-t0,1),'sec',flush=True)
def check(i):
    final=(logs/f'{i:02}.txt').read_text('ascii').splitlines()[-1].split()
    assert final[0:2]==['finished','parents']
    count=int(final[2]);assert count==len(range(i,400061,PARTS))
    with (out/f'{i:02}.txt').open('rb') as f:assert sum(1 for _ in f)==int(final[8])
    return list(map(int,final[2:10]))
def masks(paths):
    pos={sum(1<<j for j in c):1<<i for i,c in enumerate(itertools.combinations(range(11),5))}
    ans=set();rows=0
    for p in paths:
        with p.open('rb') as f:
            for row in f:
                k,*fac=map(int,row.split())
                assert len(fac)==k and len(set(fac))==k
                bits=sum(pos[x] for x in fac)
                assert bits.bit_count()==k
                ans.add(bits);rows+=1
    return rows,ans
def compare():
    sums=[sum(t) for t in zip(*(check(i) for i in range(PARTS)))]
    assert sums[0]==400061
    print('independent counters',sums,flush=True)
    b,N=masks([out/f'{i:02}.txt' for i in range(PARTS)])
    print('independent records and different labeled tables',b,len(N),flush=True)
    a,M=masks([work/'40'/f'{i}.txt' if arg.replay else work/'s40'/f'm{i}.txt' for i in range(8)])
    print('primary records and different labeled tables',a,len(M),flush=True)
    print('primary only',len(M-N),'independent only',len(N-M),flush=True)
    assert M==N
    print('OK exact equality with independent sweep.')
if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    ap=argparse.ArgumentParser()
    ap.add_argument('--run',nargs=2,type=int)
    ap.add_argument('--jobs',type=int,default=1)
    ap.add_argument('--compare',action='store_true')
    ap.add_argument('--replay',action='store_true',help='Use ReplayUpper.py scratch tree for comparison inputs')
    ap.add_argument('--below-normal',action='store_true',help='Use Windows below-normal background priority instead of idle')
    ap.add_argument('--parts',type=int,default=32)
    ap.add_argument('--work',type=Path,default=root/'work')
    ap.add_argument('--exe',type=Path)
    ap.add_argument('--tables',type=Path,default=root/'work/rebuild/work')
    ap.add_argument('--logs',type=Path,default=root/'logs/cross40')
    arg=ap.parse_args()
    PARTS=arg.parts
    work=arg.work.resolve();logs=arg.logs.resolve()
    out=work/'cross40';out.mkdir(exist_ok=True,parents=True);logs.mkdir(exist_ok=True,parents=True)
    exe=arg.exe.resolve() if arg.exe else work/('cross40.exe' if os.name=='nt' else 'cross40')
    src=arg.tables.resolve()/'g10.txt';atlas=arg.tables.resolve()/'atlas'
    if arg.run:
        i,j=arg.run;assert 0<=i<j<=PARTS
        with ThreadPoolExecutor(max_workers=arg.jobs) as group:
            list(group.map(launch,range(i,j)))
    if arg.compare:compare()
