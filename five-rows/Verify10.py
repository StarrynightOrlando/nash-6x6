"""Replay the five-row, ten-column D=12 incidence exclusion.
The final deductions about coloring, links and restored faces are mathematical
arguments in the manuscript. A signed record alone does not certify a game.
"""
from pathlib import Path
from collections import Counter
import argparse,hashlib,tempfile,subprocess,json,sys,os,shutil,time,re
ROOT=Path(__file__).resolve().parent
ROWS=ROOT/'work/d15'
DIR=ROOT/'search/ten'
EXPECTED={(0,0):967,(0,2):66,(0,6):48,(1,2):13,(2,0):332,(2,4):14,(3,0):13,(4,2):1}
PARAM=[(q,p)for q in range(5)for p in range(0,13-2*q,2)]
def rowfile(q,p,where=ROWS):return where/f'm15d12q{q}p{p}.txt'
def package():
    assert len(PARAM)==25
    for q,p in PARAM:
        rows=rowfile(q,p).read_bytes().splitlines()
        assert len(rows)==EXPECTED.get((q,p),0) and all(t for t in rows),(q,p,len(rows))
    print('OK saved D=12 inputs',len(PARAM),'tables',sum(EXPECTED.values()),'records',flush=True)
def flags():return 0x08004000 if os.name=='nt' else 0
def run(path,*args):
    print('Checking',path,*args,flush=True)
    p=subprocess.run([sys.executable,'-B',str(ROOT/path),*map(str,args)],cwd=ROOT,
                     capture_output=True,encoding='utf8',errors='replace',
                     env=dict(os.environ,PYTHONUTF8='1',PYTHONDONTWRITEBYTECODE='1'),creationflags=flags())
    print(p.stdout,end='',flush=True)
    if p.stderr:print(p.stderr,end='',file=sys.stderr,flush=True)
    p.check_returncode()
    assert p.stdout.strip(),path
def cases():
    run('search/ten/verify.py','--inputs',ROWS)
    run('audit/adversarial/check_twoholes15.py')
    run('proofs/geom/advance2/positive_q.py')
    run('proofs/geom/advance2/twisted.py','--abstract')
    run('audit/independent/match_twisted.py')
    print('OK geometric case hypotheses and the two finite ball calculations.',flush=True)
def digest(b):return hashlib.sha256(b.replace(b'\r',b'')).hexdigest()
def build(zig,where,source,sanitize):

    zig=zig or shutil.which('zig')
    compiler=[zig,'c++'] if zig else [os.environ.get('CXX','c++')]
    exe=where/(source.stem+('.exe' if os.name=='nt' else ''))
    cmd=compiler+['-std=c++20','-O3','-march=native','-UNDEBUG']
    if sanitize:cmd+=['-fsanitize=undefined','-fsanitize-trap=all']
    cmd+=[str(source),'-o',str(exe)]
    print('Building',*cmd,'source digest',digest(source.read_bytes()),flush=True)
    subprocess.run(cmd,cwd=where,env=dict(os.environ,ZIG_LOCAL_CACHE_DIR=str(where/'cache')),creationflags=flags(),check=True)
    return exe
def exhaustive(zig,sanitize,alt=False):
    with tempfile.TemporaryDirectory() as folder:
        out=Path(folder)
        src=DIR/'dual.cpp' if alt else ROOT/'search/eight/distinct.cpp'
        binary=build(zig,out,src,sanitize)
        if not alt:
            count=0
            for defect in range(4,12,2):
                for q in range(defect//2-1):
                    u=defect-2*q
                    for p in range(0,u+1,2):
                        cmd=[str(binary),str(u),str(p),'0','0','100000000','15',str(defect)]
                        sm=subprocess.run(cmd,capture_output=True,cwd=out,creationflags=flags())
                        assert sm.returncode==0 and not sm.stdout,(defect,q,p,sm.stderr[:500])
                        assert sm.stderr.startswith(b'complete ')and b'hits 0 counts ' in sm.stderr
                        count+=1
            assert count==40
            print('OK all 40 smaller-defect searches with u>=4 have zero outputs.',flush=True)
        # The slowest case last, with no pruning by records, states or time.
        for q,p in reversed(PARAM):
            u=12-2*q
            if alt:params=[str(binary),str(q),str(p)]
            else:params=[str(binary),str(u),str(p),'0','0','100000000','15','12']
            sol=subprocess.run(params,capture_output=True,cwd=out,creationflags=flags())
            msg=sol.stderr.decode('utf8',errors='replace').strip()
            raw=sol.stdout
            if alt:
                assert sol.returncode==0 and msg.startswith('finished '),(q,p,msg,sol.returncode)
                assert int(re.search(r'records (\d+)',msg)[1])==len(raw.splitlines())
                rowfile(q,p,out).write_bytes(raw)
            else:
                assert sol.returncode==(1 if raw else 0) and msg.startswith('complete '),(q,p,msg,sol.returncode)
                assert int(re.search(r'hits (\d+)',msg)[1])==len(raw.splitlines())==EXPECTED.get((q,p),0)
                assert raw.replace(b'\r',b'')==rowfile(q,p).read_bytes().replace(b'\r',b''),(q,p,'record mismatch')
            print('q',q,'p',p,msg,'digest',digest(raw),flush=True)
        if alt:run('search/ten/match.py',ROWS,out)
        print('OK exhaustive independent enumeration.' if alt else 'OK exhaustive enumeration, all 25 input streams reproduced.',flush=True)
if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--full',action='store_true',help='Also regenerate all 25 records files from the empty matrix.')
    parser.add_argument('--independent',action='store_true',help='Also run a second generator and compare by explicit row and label mappings.')
    parser.add_argument('--sanitize',action='store_true',help='Use Clang undefined-behavior traps during compilation.')
    parser.add_argument('--zig',help='Optional Zig compiler driver')
    opts=parser.parse_args()
    package()
    cases()
    if opts.full:exhaustive(opts.zig,opts.sanitize)
    if opts.independent:exhaustive(opts.zig,opts.sanitize,True)
    if not opts.full and not opts.independent:print('Saved records only. Use --full to check generator coverage.')
