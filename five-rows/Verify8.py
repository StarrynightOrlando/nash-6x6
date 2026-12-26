"""Independent small verification of the signed missing-facet lemma at 5x8.
Python 3.13 (standard library).  Uses only signed records for this test.
  --cpp optionally also builds and runs the second
implementation.  Omit -O. A solver exception or timeout is not a proof.
"""
from pathlib import Path
from collections import Counter
import itertools,subprocess,sys,os,argparse,shutil,tempfile
R=Path(__file__).resolve().parent
sys.path.insert(0,str(R/'audit/adversarial'))
from defect_all import search
from defect_compare import inspect,read_ref

def shape0(columns,p):
    assert p==2
    assert len(set(columns))<13     # equal-column obstruction
    labels=set(range(13))
    rows=[frozenset(i for i,c in enumerate(columns) if c[j]) for j in range(10)]
    assert len(set(rows))==10
    W=rows[0]|rows[1]
    assert len(W)==6 and sum(t<=W for t in rows)==4
    active=labels-W
    special=[t for t in rows if t&active]
    assert len(special)==6
    roots={i for i in active if sum(i in t for t in special)==3}
    assert len(roots)==2
    ring=[t for t in special if not t&W]
    assert len(ring)==2 and all(len(t&roots)==1 for t in ring)
    X=ring[0]&ring[1]
    assert len(X)==4 and not X&roots
    singleton=active-X-roots
    assert len(singleton)==1
    other=set(special)-set(ring)
    core={t&X for t in other}
    assert len(core)==2 and all(len(t)==2 for t in core) and set.union(set(),*core)==X
    assert all(len(t&W)==1 and singleton<=t and len(t&roots)==1 for t in other)
    assert len({t&W for t in other})==2
    for c in core:
        relevant=[t for t in other if c<=t]
        assert len(relevant)==2 and len({t&W for t in relevant})==1 and len({t&roots for t in relevant})==2
    return True

def candidates():
    for q in range(4):
        for p in range(0,11-2*q,2):
            for c in search(p,q,limit=3600):
                if q==0:assert shape0(c,p)
                yield q,p,tuple(c)

def verify(alt):
    A,counts,profiles=inspect(candidates())
    print('independent over-cover rows', [sum(y for (j,p),y in counts.items() if j==q) for q in range(4)])
    B,k2,p2=inspect(read_ref(alt))
    for q,p,c in read_ref(alt):
        if q==0:assert shape0(c,p)
    assert A==B
    ans=[sum(len(c) for (a,p),c in A.items() if a==q) for q in range(4)]
    print('signed relabeling classes',ans)
    assert ans==[2,931,106,6]
    for q in range(1,4):
        pairs=sorted((z,t) for a,z,t in profiles if a==q)
        print('q',q,'possible (z,t)',pairs)
    print('OK both searches have identical signed classes and all four geometric cases reduce as stated.')
    print('The topological and deletion arguments are in Section 8 of the paper and are separate mathematical steps.')

def compile_and_run(zig=None):

    zig=zig or shutil.which('zig')
    cc=[zig,'c++'] if zig else [os.environ.get('CXX','c++')]
    with tempfile.TemporaryDirectory() as tmp:
        target=Path(tmp)/('defect.exe' if os.name=='nt' else 'defect')
        env=dict(os.environ);env['ZIG_LOCAL_CACHE_DIR']=str(Path(tmp)/'zig')
        subprocess.run(cc+['-std=c++20','-O3','-UNDEBUG',R/'search/eight/defect.cpp','-o',target],
                       cwd=tmp,env=env,check=True)
        dst=Path(tmp)/'all.txt'
        subprocess.run([sys.executable,'-B',R/'search/eight/scan_defect.py',dst,target],cwd=tmp,check=True)
        assert dst.read_bytes().replace(b'\r',b'')==(R/'search/eight/defect-all.txt').read_bytes().replace(b'\r',b'')
        verify(dst)
if __name__=='__main__':
    if not __debug__:raise SystemExit('Run with assertions enabled')
    ap=argparse.ArgumentParser()
    ap.add_argument('--cpp',action='store_true')
    ap.add_argument('--zig')
    a=ap.parse_args()
    if a.cpp:compile_and_run(a.zig)
    else:verify(R/'search/eight/defect-all.txt')
