"""Reproduce the N=54, five missing edges, q<=2 exclusions.

Use py -B work/induction/d54/run.py, or pass --cc with the path to clang or gcc.
Only pair.c needs the ten-point catalogue. All output is kept below --out.
"""
import argparse
import os
from pathlib import Path
import shutil
import subprocess as sp
from itertools import combinations
from functools import lru_cache

from decagon import make

HERE=Path(__file__).resolve().parent
PROJECT=HERE.parents[2]
TABLE=PROJECT/'data'/'ten.txt'
DEFAULT=PROJECT/'tmp'/'cc'/'ziglang'/'zig.exe'
MIXED=[
 (1,2,24,628,26689382,0),
 (1,3,24,4036,25057328,0),
 (2,2,628,628,45161159,0),
 (2,3,628,4036,42355291,0),
 (3,3,4036,4036,11142634,0)]
PAIR=[
 (0,604922,604922,765198,765198,42,0,0),
 (1,366562,365312,1578137,3976111,177,4,4),
 (2,1167699,1161499,5850264,14678509,511,7,7),
 (3,3974451,3960185,20919411,52027682,1862,18,18)]

def possible(facets):
    n=len(facets)
    assert n==60 and len(set(facets))==n
    adj=[set() for _ in facets]
    for i,j in combinations(range(n),2):
        if (facets[i]&facets[j]).bit_count()==3:
            adj[i].add(j)
            adj[j].add(i)
    assert all(len(s)==4 for s in adj)
    @lru_cache(None)
    def search(excluded):
        left=set(range(n))-excluded
        seen={}
        for start in left:
            if start in seen:continue
            seen[start]=(0,{start})
            q=[start]
            for i in q:
                d,path=seen[i]
                for j in adj[i]&left:
                    if j not in seen:
                        seen[j]=(1-d,path|{j})
                        q.append(j)
                    elif seen[j][0]==d:
                        witness=path|seen[j][1]
                        return len(excluded)<6 and any(search(excluded|{k}) for k in witness)
        return True
    return search(frozenset())

def permute(out):
    with TABLE.open() as src,out.open('w') as dst:
        for line in src:
            i,*facets=map(int,line.split())
            def p(t):
                return sum(1<<((7*j+i)%10) for j in range(10) if t>>j&1)
            print(i,*(p(f) for f in reversed(facets)),file=dst)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cc',default=str(DEFAULT if DEFAULT.exists() else 'cc'))
    parser.add_argument('--out',type=Path,default=HERE/'build')
    parser.add_argument('--relabel',action='store_true')
    parser.add_argument('--only',choices=('decagon','mixed','pair'))
    opt=parser.parse_args()
    out=opt.out.resolve()
    out.mkdir(exist_ok=True,parents=True)
    env=os.environ.copy()
    cc=[opt.cc]
    if Path(opt.cc).stem.lower()=='zig':
        cc.append('cc')
        for v in ['GLOBAL','LOCAL']:
            env.setdefault('ZIG_'+v+'_CACHE_DIR',str(out/v))
    def run(name,src=None):
        target=out/(name+('.exe' if os.name=='nt' else ''))
        sp.run([*cc,'-O3','-UNDEBUG',str(HERE/(name+'.c')),'-o',str(target)],check=True,env=env)
        return sp.run([str(target)],stdin=src,capture_output=True,check=True,text=True)
    if opt.only in (None,'decagon'):
        make(out/'disk.in')
        with (out/'disk.in').open('rb') as src:r=run('decagon',src)
        print(r.stdout.strip(),flush=True)
        assert r.stdout.strip()=='decagon 304 24 878 0'
    if opt.only in (None,'mixed'):
        r=run('mixed')
        print(r.stdout.strip(),flush=True)
        lines=r.stdout.splitlines()
        assert lines[0]=='topologies 111912'
        assert [tuple(map(int,l.split()[1:])) for l in lines[1:]]==MIXED
    if opt.only in (None,'pair'):
        source=TABLE
        if opt.relabel:
            source=out/'ten_relabel.txt'
            permute(source)
        with source.open('rb') as src:r=run('pair',src)
        print(r.stderr.strip(),flush=True)
        assert [tuple(map(int,l.split())) for l in r.stderr.splitlines()]==PAIR
        cand=r.stdout.splitlines()
        assert len(cand)==29
        for line in cand:
            row,*facets=map(int,line.split())
            assert not possible(facets),(row,facets)
        print('Pair test, bipartite survivors 0 of',len(cand),flush=True)

if __name__=='__main__':
    if not __debug__:raise SystemExit('Run with assertions enabled')
    main()
