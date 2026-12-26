"""Compare an --extra terminal or full replay against the archived statistics."""

from pathlib import Path
import argparse,gzip,hashlib,sys,json,shutil,re
from collections import Counter,defaultdict
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(R))
from ReplayUpper import fingerprint,numlines
sys.path.insert(0,str(R/'audit/independent'))
from check_cut42 import check as verify_cuts
from check_merge40 import check as verify_map
D=R/'data'/'upper'
def summary(m,g):
    screen=Counter();end=Counter()
    for i,j in enumerate(m[str(g)]):
        assert j['parents']==len(range(i,400061,len(m[str(g)])))
        screen.update(j['screen']);end.update(j['terminal'])
    assert screen['10']==end['0']==end['2']
    if g==42:assert end['7']==0
    return dict(front=dict(screen),terminal=dict(end))
def report(base,cross,check_only=False):
    meta=json.loads((D/'totals.json').read_bytes())
    logs=base/'logs';work=base/'work'
    a=summary(meta,42);b=summary(meta,40)
    for goal in (42,40):
        for i,j in enumerate(meta[str(goal)]):
            stem=work/str(goal)/f'{i}.txt'
            assert fingerprint(stem)==j['digest'] and numlines(stem)==j['rows']
            end=j['terminal']
            stats=lambda name:{x:int(y) for x,y in re.findall(r'(\d+)=(\d+)',(logs/f'{name}{goal}-{i}.log').read_text('ascii').splitlines()[-1])}
            final=stats('filter');ind=stats('recheck')
            assert final==end,(goal,i,final,end)
            assert all(final[x]==ind[x] for x in ('0','1','2','3','7'))
            with stem.with_suffix('.res').open('rb') as f,stem.with_suffix('.alt').open('rb') as k:
                assert Counter(tuple(s.split()[:-1]) for s in f)==Counter(tuple(s.split()) for s in k)
    print('Both complete checkpoint filter replays match, including independent terminal programs.')
    groups=defaultdict(set)
    src=work/'completed40.txt';classes=work/'classes40.txt'
    for p in (src,classes):
        packed=gzip.decompress((D/(p.name+'.gz')).read_bytes())
        assert hashlib.sha256(packed).hexdigest()==meta['relabel'][p.name]['raw']
        assert p.read_bytes().replace(b'\r',b'')==packed.replace(b'\r',b'')
    for row in src.read_bytes().splitlines():
        toks=row.split();n,selection=map(int,toks[:2]);F=list(map(int,toks[2:n+2]))
        assert len(set(F))==n and selection.bit_count()==40 and selection>>n==0
        S=tuple(sorted(x for i,x in enumerate(F) if selection>>i&1))
        groups[tuple(sorted(F))].add(S)
    totals=[len(s) for s in groups.values()]
    assert len(totals)>0 and max(totals)<441
    verify_map(src,classes,work/'mapping.cert')
    marked=dict(source=numlines(src),tables=len(totals),sets=sum(totals),maximum=max(totals),representatives=numlines(classes),
                histogram=dict(sorted(Counter(totals).items())))
    assert marked['source']==b['terminal']['7']
    print('40-set families',marked)
    # The independent cut checker consumes no interspersed C++ orientation data.
    raw=work/'radon42.rows';proof=work/'radon42.cuts.json'
    verify_cuts(raw,proof)
    radon=(logs/'radon42.log').read_text().splitlines()[-1].split()
    assert radon[0]=='rows' and int(radon[1])==a['terminal']['0'] and radon[6]=='stats'
    stat=list(map(int,radon[7:15]))
    assert stat[6]==numlines(raw)
    cut=dict(table_count=int(radon[1]),max_for_table=int(radon[5]),states=stat[0],bipartite=stat[5],
             left=stat[6],direct=sum('cycle' in o for o in json.loads(proof.read_bytes())))
    cut['blocked']=cut['left']-cut['direct']
    print('42-set independent proof',cut)
    cov=Counter();classes_seen=set();diag=Counter()
    for tag,rec in sorted(meta['packets'].items()):
        stem=work/'packets'/tag
        rows=stem.with_suffix('.txt')
        assert hashlib.sha256(rows.read_bytes()).hexdigest()==rec['text']
        assert hashlib.sha256(stem.with_suffix('.cov').read_bytes()).hexdigest()==rec['cover']
        current={tuple(map(int,v.split())) for v in rows.read_bytes().splitlines()}
        assert len(current)==rec['inputs']==numlines(rows) and not classes_seen&current
        classes_seen|=current;diag.update(rec['categories'])
        cl=(logs/(tag+'-lift-check.log')).read_text().splitlines()
        assert cl[0]=='CONDITIONAL ON E(5,6)<=40' and cl[-1].startswith('OK rows ')
        assert ('CHECKING EXTERIOR <=35' in cl)==(meta['cap']==35)
        py=(logs/(tag+'-lift-python.log')).read_text().splitlines()
        assert py[-1].startswith('OK ')
        stats={k:int(v) for k,v in re.findall(r'([A-Za-z-]+) (\d+)',cl[-1]) if k!='seconds'}
        assert rec['inputs']==stats['rows']
        assert sum(stats[k] for k in ('K-excluded','G-excluded','empty','covers','exact'))==stats['splits']+stats['rows']
        cov.update(stats)
    assert cov['rows']==marked['representatives']
    assert classes_seen=={tuple(map(int,v.split())) for v in classes.read_bytes().splitlines()}
    print('Six-row C17 and Python verified inputs',dict(cov),'diagnostics',dict(diag))
    obj={'42':a,'40':b,'mapping':marked,'cover':dict(cov),'diagnostics':dict(diag),'cuts':cut,'cap':meta['cap'],'stage':'terminal-replay'}
    if cross:
        log=Path(cross).read_text(encoding='utf-8-sig').splitlines()
        assert log[-1]=='OK exact equality with independent sweep.'
        assert log[-2]=='primary only 0 independent only 0'
        right=list(map(int,log[-3].split()[-2:]));left=list(map(int,log[-4].split()[-2:]))
        assert right[0]==b['terminal']['0'] and right[1]==left[1]
        obj['cross']=dict(primary=right[0],independent=left[0],unique=left[1])
    path=D/'verification.json'
    expected=json.loads(path.read_bytes())
    if not cross:expected.pop('cross',None)
    assert expected==json.loads(json.dumps(obj))
    print('OK all counts match',path)
    return obj

if __name__=='__main__':
    if not __debug__:raise SystemExit('Run with assertions enabled')
    ap=argparse.ArgumentParser()
    ap.add_argument('--replay',type=Path,required=True)
    ap.add_argument('--cross',type=Path)
    ap.add_argument('--check-only',action='store_true',help='Compare against the archive without modifying it')
    opt=ap.parse_args()
    dat=report(opt.replay.resolve(),opt.cross,opt.check_only)
