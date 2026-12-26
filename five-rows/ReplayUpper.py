"""Independent offline replay of the finite upper-bound computation.
Run from the study root. Produces a separate workspace under --scratch.
No downloads. The compact commands in this module do not execute the PDF
or any commands from supplied research text.
"""
import argparse,contextlib,concurrent.futures as cf,gzip,hashlib,itertools,json,os
from collections import Counter
from pathlib import Path
import re,shutil,subprocess,sys,time,threading
ROOT=Path(__file__).resolve().parent
SOURCES={
 'extend':'proofs/upper6/extend.cpp','shell':'proofs/upper6/shell.cpp',
 'gale':'proofs/upper6/gale.cpp','small10':'proofs/upper6/small10.c','links':'search/forty/links.cpp',
 'linkvalue':'search/forty/linkvalue.cpp','sh40':'search/forty/sh40.cpp',
 'paircheck':'search/forty/paircheck.cpp','canonical':'search/forty/canonical.cpp',
 'batch_lift':'proofs/geom/batch_lift.cpp',
 'radon42':'audit/independent/radon42.c','liftcheck':'audit/independent/liftcheck.c','local_verify':'audit/independent/local_verify.c',
 'route':'audit/independent/route.c','route4':'audit/independent/route4.c',
 'cross40':'audit/independent/cross40.c','recheck40':'audit/independent/recheck40.c'
}
SYSTEM=os.name=='nt'
def fingerprint(p):
    d=hashlib.sha256()
    with p.open('rb') as f:
        for t in iter(lambda:f.read(1<<20),b''):d.update(t.replace(b'\r',b''))
    return d.hexdigest()
def numlines(p):
    with p.open('rb') as f:return sum(t.count(b'\n') for t in iter(lambda:f.read(1<<20),b''))
_log_lock=threading.Lock()
def report(*s):
    with _log_lock:print(*s,flush=True)
def require(cond,label):
    if not cond: raise AssertionError(str(label))
def exe(name):return BIN/(name+('.exe' if SYSTEM else ''))
def low():return 0x08000000|0x00004000 if SYSTEM else 0
def execute(command,work=None,inp=None,out=None,err=None,echo=True):
    command=list(map(str,command))
    if echo:report(' '.join(command))
    with contextlib.ExitStack() as stack:
        def file(p,mode):
            if p is None:return None
            if 'w' in mode:p.parent.mkdir(parents=True,exist_ok=True)
            return stack.enter_context(p.open(mode))
        env=os.environ.copy()
        env['PYTHONUTF8']='1';env['PYTHONDONTWRITEBYTECODE']='1'
        env['ZIG_LOCAL_CACHE_DIR']=str(TMP/'zig-cache')
        subprocess.run(command,cwd=work or TMP,env=env,check=True,creationflags=low(),
                    stdin=file(inp,'rb'),stdout=file(out,'wb'),stderr=file(err,'wb'))
def code(name,*args,**kwargs):execute([exe(name),*args],**kwargs)
def py(file,*args,**kwargs):execute([sys.executable,'-B',ROOT/file,*args],**kwargs)
def build(names=None):

    zig=arg.zig or shutil.which('zig')
    if zig:report('Zig driver',zig)
    for t,name in SOURCES.items():
        if names and t not in names:continue
        source=ROOT/name; cpp=name.endswith('.cpp')
        if zig: cc=[zig,'c++' if cpp else 'cc']
        else: cc=[os.environ.get('CXX' if cpp else 'CC','c++' if cpp else 'cc')]
        flags=['-std=c++20' if cpp else '-std=c17','-O3','-march=native','-UNDEBUG']
        if t in ('shell','sh40','cross40','recheck40','route','route4') and arg.portable:
            flags+=['-include',ROOT/'checks/pext_portable.h']
        execute(cc+flags+[source,'-o',exe(t)])
    report('Build complete')
def prep5():
    counts={6:1,7:2,8:8,9:322,10:400061}
    for m in range(6,11):
        path=BASE/f'g{m}.txt'
        code('extend',m,8,1,inp=BASE/f'g{m-1}.txt' if m>6 else None,out=path,err=LOG/f'g{m}.log')
        require(numlines(path)==counts[m],('parent count',m))
        report('dimension 5, M',m,counts[m],fingerprint(path))
        if arg.extra and m>6:
            code('route',m,BASE/f'g{m-1}.txt',path,out=LOG/f'independent_{m}.log')
    # Directly exclude both 40 and 42, without the 5-by-5 external theorem.
    code('small10',inp=BASE/'g10.txt',out=LOG/'small10.log')
    require('bipartite >= 40 none' in (LOG/'small10.log').read_text(),'unexcluded missing label')
    report((LOG/'small10.log').read_text().strip())
def parallel(func,tasks):
    with cf.ThreadPoolExecutor(max_workers=arg.jobs) as ex:
        for result in ex.map(func,tasks):
            if result:report(result)
def prep4():
    counts={5:1,6:2,7:5,8:37,9:1143,10:162246}
    for m in range(5,11):
        path=ATLAS/f'a{m}.txt'
        code('links',m,1,inp=ATLAS/f'a{m-1}.txt' if m>5 else None,out=path,err=LOG/f'a{m}.log')
        require(numlines(path)==counts[m],('link count',m))
        report('dimension 4, M',m,counts[m],fingerprint(path))
        if arg.extra and m>5:code('route4',m,ATLAS/f'a{m-1}.txt',path,out=LOG/f'link_{m}.log')
    def score(it):
        m,i,p=it;dst=ATLAS/f'v{m}-{i}.txt'
        code('linkvalue',m,i,200000,p,inp=ATLAS/f'a{m}.txt',out=dst,err=LOG/f'v{m}-{i}.log')
        require(numlines(dst)==len(range(i,counts[m],p)),('local table count',it))
        return f'checked local bounds {m}.{i}, {numlines(dst)} input rows'
    parallel(score,[(m,i,p) for m in range(5,11) for p in [4 if m==10 else 1] for i in range(p)])
    if arg.extra:
        empty=BASE/'local-bad.txt'
        code('local_verify',ATLAS,out=empty,err=LOG/'local-independent.log')
        require(empty.stat().st_size==0,'independent link check inconclusive')
        log=(LOG/'local-independent.log').read_text()
        require(log.count('0 unexcluded,')==6 and 'finished 10 162246:' in log,'incomplete local check')
    report('4-dimensional local tests complete')
def expected(goal):return 6 if goal==42 else 8
def mainout(goal,i):return BASE/str(goal)/f'{i}.txt'
def parseprogress(goal,idx,limit):
    log=(LOG/f'm{goal}-{idx}.log').read_text('utf-8')
    reports=re.findall(r'nparents=(\d+) .*?\n((?:\d+=\d+ )+)',log)
    require(reports,('no final counter',goal,idx))
    size,stats=reports[-1];stat={int(x):int(y) for x,y in re.findall(r'(\d+)=(\d+)',stats)}
    require(int(size)==limit,(goal,idx,'unexpected parent count',size,limit))
    path=mainout(goal,idx)
    require(stat.get(10,0)==numlines(path),(goal,idx,'incorrect candidate count'))
    return dict(parents=int(size),rows=stat.get(10,0),digest=fingerprint(path),stats=stat)
def split_parents(source,parts):
    # Make each input stream explicit. An independent pass interleaves them
    # and checks exact equality with the original sequence, including EOF.
    dst=[BASE/'parents'/f'p{parts}_{j}.txt' for j in range(parts)]
    dst[0].parent.mkdir(exist_ok=True,parents=True)
    with contextlib.ExitStack() as stack,source.open('rb') as src:
        outs=[stack.enter_context(f.open('wb')) for f in dst]
        for line_no,line in enumerate(src):
            require(line.strip() and len(line)<2048 and line.endswith(b'\n'),('parent line',line_no))
            outs[line_no%parts].write(line)
    with contextlib.ExitStack() as stack,source.open('rb') as src:
        ins=[stack.enter_context(f.open('rb')) for f in dst]
        for rows in itertools.zip_longest(*ins):
            for row in rows:
                if row is not None:require(row==src.readline(),'incorrect parent interleave')
        require(src.read(1)==b'','parent stream truncated')
    counts=[numlines(f) for f in dst]
    require(counts==[len(range(j,400061,parts)) for j in range(parts)],('incomplete split',counts))
    report('Reassembled and compared all',sum(counts),'parents in',parts,'streams.')
    return dst
def sweep(goals):
    # Reproduce the original split. Re-running is safe within this replay directory.
    n=400061;path=BASE/'g10.txt'
    require(numlines(path)==n,'prepare the bases first')
    original=fingerprint(path)
    streams={g:split_parents(path,expected(g)) for g in goals}
    def task(x):
        goal,i=x
        p=expected(goal);limit=min(arg.sample or n,len(range(i,n,p)))
        target=mainout(goal,i);err=LOG/f'm{goal}-{i}.log'
        stream=streams[goal][i]
        name='shell' if goal==42 else 'sh40'
        cmd=[0,7 if goal==42 else 8,goal,limit,0,1]
        before=fingerprint(stream)
        report('sweep input',goal,'residue',i,'mod',p,'SHA256',before)
        code(name,*cmd,inp=stream,out=target,err=err)
        require(fingerprint(stream)==before,('changed input',goal,i))
        data=parseprogress(goal,i,limit)
        data.update(goal=goal,offset=i,stride=p,source=original,input=before,program=name,arguments=cmd)
        (LOG/f'm{goal}-{i}.json').write_text(json.dumps(data,indent=2))
        return f'sweep {goal} shard {i} complete: {limit} parents, {data["rows"]} candidates'
    parallel(task,[(g,i) for g in goals for i in range(expected(g))])
    require(fingerprint(path)==original,'parent file changed during sweep')
def finish(goals):
    # Stream all rows from each shard; do not identify isomorphic classes here.
    def task(x):
        g,i=x;src=mainout(g,i);out=src.with_suffix('.res')
        if arg.mode in ('all','finish','sample'):
            parseprogress(g,i,min(arg.sample or 400061,len(range(i,400061,expected(g)))))
        log=LOG/f'filter{g}-{i}.log'
        code('gale' if g==42 else 'paircheck',g,0,inp=src,out=out,err=log)
        last=log.read_text().splitlines()[-1]
        stats={int(x):int(y) for x,y in re.findall(r'(\d+)=(\d+)',last)}
        require(stats[0]==numlines(src)==stats[2] and stats[7]==numlines(out),('incomplete terminal filter',g,i))
        if g==42:require(not stats[7],('42 remains',i))
        if arg.extra:
            alt=out.with_suffix('.alt')
            other=LOG/f'recheck{g}-{i}.log'
            code('recheck40',ATLAS,g,inp=src,out=alt,err=other)
            extra={int(x):int(y) for x,y in re.findall(r'(\d+)=(\d+)',other.read_text().splitlines()[-1])}
            match=[0,1,2,3,7,8] if g==40 else [0,1,2,3,7]
            require(all(stats[k]==extra[k] for k in match),('independent counting failure',g,i,stats,extra))
            with out.open('rb') as f,alt.open('rb') as z:
                require(Counter(tuple(x.split()[:-1]) for x in f)==Counter(tuple(x.split()) for x in z),
                        ('independent filtering failure',g,i))
            report(f'Independent balanced filtering {g}.{i} verified')
        return f'terminal filter {g}.{i}: {last}'
    parallel(task,[(g,i) for g in goals for i in range(expected(g))])
    if 42 in goals and arg.extra and not arg.sample:
        # Alternative route. It may keep extra candidates; only a complete cycle audit counts.
        raw=BASE/'alpha42-combined.txt'
        concatenate([mainout(42,i) for i in range(6)],raw)
        left=BASE/'radon42.rows'
        code('radon42',42,inp=raw,out=left,err=LOG/'radon42.log')
        py('audit/independent/cutproof42.py',left,out=LOG/'cycle42.log')
        py('audit/independent/check_cut42.py',left)
    if 40 in goals:
        raw=BASE/'completed40.txt'
        concatenate([mainout(40,i).with_suffix('.res') for i in range(8)],raw)
        reps=BASE/'classes40.txt'
        code('canonical','0',inp=raw,out=reps,err=LOG/'merge40.log')
        if arg.sample:return
        require(numlines(reps)>0,'No classes, unexpected')
        py('checks/forty_to_upper.py',raw)
        verify_mapping(raw,reps)
        compare_classes(reps)
def concatenate(files,target):
    with target.open('wb') as f:
        for p in files:
            with p.open('rb') as g:shutil.copyfileobj(g,f)
def verify_mapping(raw,reps):
    proof=BASE/'mapping.cert'
    py('audit/independent/merge40.py',raw,reps,proof,out=LOG/'merge-independent.log')
    py('audit/independent/check_merge40.py',raw,reps,proof)
def readrows(path):
    if path.name.endswith('.gz'):
        with gzip.open(path,'rt',encoding='ascii') as f:r=[tuple(map(int,l.split())) for l in f if l.strip()]
    else:
        with path.open('r',encoding='ascii') as f:r=[tuple(map(int,l.split())) for l in f if l.strip()]
    require(len(set(r))==len(r) and all(len(f)==40 for f in r),'invalid anchor file')
    return set(r)

def casefiles():
    meta=json.loads((PACK/'totals.json').read_bytes())
    cap=meta['cap'];require(cap in (35,37),'Unexpected lift bound')
    b='packets35' if cap==35 else 'packets'
    return [PACK/b/(tag+'.txt.gz') for tag in sorted(meta['packets'])],cap
def certification_inputs():
    # The lift argument uses only selected families, never an omitted facet or sign.
    # Work with exact whole-row representatives. The explicit mappings are checked.
    cases=set()
    for path in casefiles()[0]:
        s=readrows(path)
        require(not cases.intersection(s),('duplicate packet',path))
        cases|=s
    return cases
def expand(path,dest):
    dest.parent.mkdir(parents=True,exist_ok=True)
    with gzip.open(path,'rb') as f,dest.open('wb') as g:
        shutil.copyfileobj(f,g)
def compare_classes(reps):
    computed=readrows(reps);provided=certification_inputs()
    require(computed==provided,('wrong anchor set',len(computed-provided),len(provided-computed)))
    report('All candidate representatives agree:',len(computed))
def replay_lift():
    files,cap=casefiles()
    args=['--max40']+(['--tight'] if cap==35 else [])
    require(files,'No final lift packets in this copy.')
    def task(x):
        name=x.name.split('.')[0]
        cs=BASE/'packets'/(name+'.txt');pr=cs.with_suffix('.cov')
        expand(x,cs);expand(x.with_name(name+'.cov.gz'),pr)
        independent=LOG/(name+'-lift-check.log')
        code('liftcheck',cs,pr,*args,out=independent,err=independent.with_suffix('.err'),echo=False)
        require(independent.read_text().splitlines()[-1].startswith(f'OK rows {numlines(cs)} '),('C audit',name))
        require(('CHECKING EXTERIOR <=35' in independent.read_text())==(cap==35),('C bound',name))
        if arg.extra:
            lp=LOG/(name+'-lift-python.log')
            py('proofs/geom/batch_verify.py',cs,pr,*args,out=lp,echo=False)
            require(lp.read_text().splitlines()[-1].startswith('OK '),('Python audit',name))
        return f'Lift {name} checked: {numlines(cs)} families (under E(5,6)<=40).'
    parallel(task,files)
    report('OK all supplied lift certificates. Conditional on the 40-pair bound. Exterior cap',cap)
def replay_terminal(goals):
    # This mode starts at released checkpoint data. It does NOT prove coverage.
    meta=json.loads((PACK/'totals.json').read_text(encoding='utf-8'))
    if 40 in goals:
        for i in sorted((PACK/'atlas').glob('*.txt.gz')):expand(i,ATLAS/i.name[:-3])
        if arg.extra:
            code('local_verify',ATLAS,out=BASE/'local-bad.txt',err=LOG/'local-independent.log')
            require((BASE/'local-bad.txt').stat().st_size==0,'bad local test')
            audit=(LOG/'local-independent.log').read_text()
            require(audit.count('0 unexcluded,')==6 and 'finished 10 162246:' in audit,'incomplete local check')
    for g in goals:
        for i in range(expected(g)):
            path=mainout(g,i)
            expand(PACK/str(g)/f'{i}.txt.gz',path)
            record=meta[str(g)][i]
            require(numlines(path)==record['rows'] and fingerprint(path)==record['digest'],('checkpoint mismatch',g,i))
    finish(goals)
    if 40 in goals:replay_lift()
    report('OK released checkpoints checked. For full coverage run --mode all.')
def replay_selected():
    # Fastest independent replay of just the mapping and lift certificates.
    for stem in ('completed40.txt','classes40.txt','mapping.cert'):
        expand(PACK/(stem+'.gz'),BASE/stem)
    py('checks/forty_to_upper.py',BASE/'completed40.txt')
    py('audit/independent/check_merge40.py',BASE/'completed40.txt',BASE/'classes40.txt',BASE/'mapping.cert')
    compare_classes(BASE/'classes40.txt')
    replay_lift()
    report('OK selected patterns and lift proofs only. Full coverage is not checked by this mode.')
def corroborate():
    # Run after --mode all, or after --mode prepare and --mode terminal.
    require(numlines(BASE/'g10.txt')==400061,'Need the parent list from mode prepare')
    for i,rec in enumerate(json.loads((PACK/'totals.json').read_text(encoding='utf-8'))['40']):
        require(numlines(mainout(40,i))==rec['rows'],'Need full 40 output from mode all or terminal')
    params=['--replay','--jobs',arg.jobs,'--work',BASE,'--tables',BASE,'--logs',LOG/'cross40','--exe',exe('cross40')]
    if not arg.compare_only:
        x,y=arg.cross_range or (0,32)
        require(0<=x<y<=32,'bad cross range')
        params+=['--run',x,y]
    if arg.compare_only or not arg.cross_range:params+=['--compare']
    py('checks/independent_sweep.py',*params)
def main():
    goals=[arg.goal] if arg.goal else [42,40]
    if arg.mode in ('all','build','baseline','terminal','sample','lifts','prepare','selected','cross'):
        names=None
        if arg.mode=='terminal':names=('gale','paircheck','canonical','radon42','local_verify','liftcheck','recheck40')
        if arg.mode in ('lifts','selected'):names=('liftcheck',)
        if arg.mode=='cross':names=('cross40',)
        if arg.mode=='sample' and (BIN/'compiled').exists():names=()
        if names!=():build(names)
        if names is None:(BIN/'compiled').write_text('Build finished')
    if arg.mode in ('all','prepare','baseline'):
        prep5()
        if 40 in goals:prep4()
    if arg.mode in ('all','sweep','sample'):sweep(goals)
    if arg.mode in ('all','finish','sample'):finish(goals)
    if arg.mode=='terminal':replay_terminal(goals)
    if arg.mode=='selected':replay_selected()
    if arg.mode=='cross':corroborate()
    if arg.mode=='lifts' or (arg.mode in ('all','finish') and 40 in goals):replay_lift()
    if arg.mode=='sample':report('SAMPLE ONLY. This run does not certify full coverage.')
    if arg.mode in ('all','finish') and 40 in goals and 42 not in goals:report('The lift checks assume the 42-threshold exclusion.')
    report('Done',arg.mode,goals,'in',TMP)
if __name__=='__main__':
    if not __debug__:raise SystemExit('Run with assertions enabled.')
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--mode',choices=['all','build','prepare','sweep','finish','terminal','lifts','sample','baseline','selected','cross'],required=True)
    ap.add_argument('--goal',type=int,choices=[40,42])
    ap.add_argument('--extra',action='store_true',help='Use additional independent checker sources.')
    ap.add_argument('--sample',type=int,help='First n parents per shard for mode sample only.')
    ap.add_argument('--jobs',type=int,default=4,help='Maximum parallel replay workers.')
    ap.add_argument('--zig',help='Optional executable path for the Zig compiler driver.')
    ap.add_argument('--scratch',type=Path,default=ROOT/'work/rebuild',help='Separate reusable directory for this replay.')
    ap.add_argument('--portable',action='store_true',help='Substitute a software bit-extraction function if BMI2 is absent.')
    ap.add_argument('--cross-range',nargs=2,type=int,help='Optional interval of independent shards [a,b), among 32, for mode cross')
    ap.add_argument('--compare-only',action='store_true',help='Compare after all 32 independent shards have been run')
    arg=ap.parse_args()
    require(arg.jobs>0,'jobs must be positive')
    if arg.mode=='sample':arg.sample=arg.sample or 2;require(arg.sample>0,'sample must be positive')
    elif arg.sample is not None:raise SystemExit('--sample is confined to mode sample')
    TMP=arg.scratch.resolve()
    require(TMP!=ROOT and TMP!=(ROOT/'work').resolve(),'Use an isolated scratch subdirectory.')
    PACK=ROOT/'data'/'upper'
    BASE=TMP/'work';LOG=TMP/'logs';BIN=TMP/'bin';ATLAS=BASE/'atlas'
    for p in (TMP,BASE,LOG,BIN,ATLAS):p.mkdir(exist_ok=True,parents=True)
    main()
