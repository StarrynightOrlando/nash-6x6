"""Eight-flip restricted upper bound. Default checks the two last witnesses.
--full rebuilds and reruns the exhaustive radius-eight computation. No network.
"""
from pathlib import Path
import tempfile,hashlib,sys,os,re,subprocess,shutil,argparse
from collections import Counter
ROOT=Path(__file__).resolve().parent
DIR=ROOT/'search/eight'
sys.path.insert(0,str(DIR))
from check8 import audit
def read(p):return Counter(tuple(map(int,l.split())) for l in p.read_bytes().splitlines() if l.strip())
def logcheck(p):
    rows=p.read_text('ascii').splitlines()
    data=[]
    for l in rows:
        if not l.startswith('distance '):continue
        d,pre=l.split(' next ');k=int(d.split()[1]);assert k==len(data)
        values={int(i):int(j) for i,j in re.findall(r'(\d+)=(\d+)',d)}
        assert values[10]==0
        data.append((values[0],values[7],values[8],int(pre.split()[0])))
    assert [a[0] for a in data]==[1,29,436,4686,40844,306213,2038665,11128022,14344039]
    assert [a[3] for a in data]==[a[0] for a in data[1:]]+[0]
    assert [sum(a[k] for a in data) for k in range(3)]==[27862935,18716,2]
    assert rows[-1]=='total 27862935 survived 2 limit 0'
    return data
def build(zig):

    zig=zig or shutil.which('zig')
    cc=[zig,'c++'] if zig else [os.environ.get('CXX','c++')]
    with tempfile.TemporaryDirectory() as d:
        path=Path(d);binary=path/('reach8.exe' if os.name=='nt' else 'reach8')
        env=dict(os.environ);env['ZIG_LOCAL_CACHE_DIR']=str(path/'cache')
        subprocess.run(cc+['-std=c++20','-O3','-march=native','-UNDEBUG',DIR/'packed.cpp','-o',binary],
                       cwd=d,env=env,check=True)
        dst=path/'result.txt';log=path/'counters.txt'
        with (DIR/'base8.txt').open('rb') as src,dst.open('wb') as out,log.open('wb') as err:
            ret=subprocess.run([binary,'8','26','1'],stdin=src,stdout=out,stderr=err,
                creationflags=0x08004000 if os.name=='nt' else 0,cwd=path)
        assert ret.returncode==1,ret.returncode # 1 = some records to verify separately
        assert logcheck(log)==logcheck(ROOT/'logs/r8_8b.log')
        assert read(dst)==read(DIR/'last8.txt')
        print('OK complete radius-8 regeneration.')
if __name__=='__main__':
    if not __debug__:raise SystemExit('Run with assertions enabled')
    ap=argparse.ArgumentParser()
    ap.add_argument('--full',action='store_true')
    ap.add_argument('--zig')
    opt=ap.parse_args()
    if opt.full:build(opt.zig)
    else:print('Reference output checks only. Use --full for exhaustive recomputation.')
    logcheck(ROOT/'logs/r8_8b.log')
    assert sum(read(DIR/'last8.txt').values())==2
    audit(DIR/'last8.txt')
