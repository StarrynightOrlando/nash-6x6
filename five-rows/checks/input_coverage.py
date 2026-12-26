"""Check the extra full upper-bound sweeps, including the physical input streams.

For a fresh run in WORK use python -B checks/input_coverage.py WORK.
It checks all input streams against the new g10.txt and compares the new
terminal inputs with the distributed archive. --record adds a report to
data/upper. No recorded result is needed by the two main generators.
"""
import argparse,itertools,hashlib,gzip,json,contextlib,re,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/'data/upper'
sys.path.insert(0,str(ROOT))
from ReplayUpper import fingerprint,numlines
def check(work,goals):
    w=work/'work';logs=work/'logs'
    orig=w/'g10.txt';n=400061
    h=fingerprint(orig)
    assert h=='9ea8abb4619ac17b8a9aca5898a5372485395daead1ffff4bf198d7ce7bb09ff'
    meta=json.loads((DATA/'totals.json').read_bytes())
    result={'input':h,'parent_rows':n,'normalization':'SHA-256 after removing carriage returns','goals':{}}
    if 40 in goals:
        for f in meta['atlas']:
            g=w/'atlas'/f
            assert g.is_file()
            assert g.read_bytes().replace(b'\r',b'')==gzip.decompress((DATA/'atlas'/(f+'.gz')).read_bytes()).replace(b'\r',b'')
        result['four_dimensional_identical_files']=len(meta['atlas'])
    for g in goals:
        p=6 if g==42 else 8
        z=[w/'parents'/f'p{p}_{i}.txt' for i in range(p)]
        with contextlib.ExitStack() as stack,orig.open('rb') as src:
            digits=[stack.enter_context(y.open('rb'))for y in z]
            count=[0]*p
            for j,line in enumerate(src):
                assert digits[j%p].readline()==line
                count[j%p]+=1
            assert sum(count)==n and all(f.read(1)==b'' for f in digits)
        group=[]
        for i,y in enumerate(z):
            m=meta[str(g)][i]
            a=json.loads((logs/f'm{g}-{i}.json').read_bytes())
            assert [a['offset'],a['stride'],a['goal']]==[i,p,g]
            assert a['source']==h
            assert a['input']==fingerprint(y)
            assert a['parents']==count[i]==m['parents']==len(range(i,n,p))
            assert a['arguments']==[0,7 if g==42 else 8,g,count[i],0,1]
            assert a['program']==('shell' if g==42 else 'sh40')
            target=w/str(g)/f'{i}.txt'
            assert a['digest']==m['digest']==fingerprint(target)
            assert a['rows']==m['rows']==numlines(target)
            assert a['stats']==m['screen'],(g,i,'screen counters',a['stats'],m['screen'])
            # Compare the complete text, not only counts or a fingerprint.
            with gzip.open(DATA/str(g)/f'{i}.txt.gz','rb')as src,target.open('rb') as dst:
                for line in src:assert line.rstrip(b'\r\n')==dst.readline().rstrip(b'\r\n')
                assert not dst.read(1)
            print(g,i,count[i],a['rows'],a['digest'],flush=True)
            group.append(a)
        result['goals'][str(g)]=group
    print('OK all physical splits reassembled exactly. Fresh terminal inputs and all counters agree.')
    return result
def cross(work):
    logs=work/'logs/cross40';inputs=work/'work/cross40'
    if not logs.exists():return None
    vals=[]
    for i in range(32):
        f=logs/f'{i:02d}.txt';z=inputs/f'{i:02d}.txt'
        line=f.read_text(encoding='ascii').splitlines()[-1].split()
        assert line[:2]==['finished','parents'] and int(line[2])==len(range(i,400061,32))
        assert numlines(z)==int(line[8])
        vals.append({'offset':i,'parents':int(line[2]),'records':int(line[8]),'digest':fingerprint(z),'counters':list(map(int,line[3:10]))})
    assert sum(t['parents']for t in vals)==400061
    assert sum(t['records']for t in vals)==1496622
    print('OK separate 32-way traversal',sum(t['parents'] for t in vals),'parents',sum(t['records']for t in vals),'records.')
    return vals
if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    ap=argparse.ArgumentParser()
    ap.add_argument('workspace',type=Path)
    ap.add_argument('--goal',type=int,choices=[40,42])
    ap.add_argument('--record',action='store_true')
    ap.add_argument('--cross-root',type=Path,help='Directory with a second 32-way traversal')
    a=ap.parse_args()
    d=check(a.workspace.resolve(),[a.goal]if a.goal else [42,40])
    if a.cross_root is not None:
        d['cross']=cross(a.cross_root.resolve())
        assert d['cross']
    if a.record:
        assert len(d['goals'])==2
        target=DATA/'input_coverage.json'
        target.write_text(json.dumps(d,indent=2,sort_keys=True)+'\n',encoding='ascii',newline='\n')
