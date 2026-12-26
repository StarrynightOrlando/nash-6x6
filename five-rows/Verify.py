"""Exact replay of examples and structural checks for the article. Standard library only.
This does not replace the exhaustive upper-bound sweeps.
"""
from pathlib import Path
import tempfile,hashlib,subprocess,sys,os,json
BASE=Path(__file__).resolve().parent
def run(filename,*args,cwd=BASE):
    print('\n###',filename,*args,flush=True)
    env=os.environ.copy()
    env['PYTHONUTF8']='1'
    subprocess.run([sys.executable,'-B',str(BASE/filename),*map(str,args)],cwd=cwd,check=True,env=env)
def digest(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for x in iter(lambda:f.read(1024*1024),b''):h.update(x)
    return h.hexdigest()
def family():
    run('certificates/verify39.py')
    run('certificates/strong.py')
    run('audit/independent/compact7_audit.py')
    run('audit/independent/compact7_radius.py')
    run('audit/independent/compact7_direct.py')
    run('audit/independent/compact7_post.py')
    run('audit/independent/compact7_packing.py')
    run('audit/independent/countercheck.py','certificates/game39.json')
    run('audit/independent/countercheck.py',*[f'certificates/short{n}.json' for n in (8,10,12)])
    run('certificates/sequence.py','--audit')
    run('certificates/six.py','6')
    run('audit/independent/countercheck.py','certificates/swap6x6.json')
    run('proofs/geom/core_lift.py','--compare-core')
def extended():
    run('checks/sixrows.py')
    run('audit/adversarial/analytic5_check.py')
    run('certificates/six.py','8','10','12')
    run('audit/independent/compact7_flip.py')
    run('audit/independent/compact7_flip6.py')
    run('proofs/geom/core_audit.py')
    run('proofs/geom/strong_anchor.py')
    run('proofs/geom/strong_partial.py')
    run('audit/independent/countercheck.py','certificates/near6_record.game.json','certificates/high8_record.stellar.game.json')
    run('audit/independent/radon.py')
    run('audit/independent/double.py')
    run('audit/independent/short.py')
    run('audit/independent/extension.py')
    run('proofs/geom/single.py')
    run('proofs/geom/oneflip.py')
    run('certificates/blocks.py')
    run('certificates/precision.py')
    run('certificates/generate.py','--compare')
    run('audit/independent/blocks_audit.py')
    run('audit/independent/radius.py')
    run('proofs/geom/flag_lift.py')
    run('search/real/FlagRecurrence.py','--family')
    run('search/real/local4.py','--examples','--audit')
    run('proofs/geom/check_lift.py','--inputs','--detail')
def structures():
    for name in ('VerifyExchange.py','anti.py --examples','anti_second.py','AntiGame.py 6 8','link_verify.py','Spectrum.py','SpectrumLift.py'):
        p,*args=name.split()
        run('search/real/advance/'+p,*args,cwd=BASE/'search/real/advance')
    for name in ('test_restore.py','verify_lex6.py --full','lex_local_obstruction.py','random_lift.py','verify_flip6.py --full'):
        p,*args=name.split()
        run('proofs/geom/advance/'+p,*args,cwd=BASE/'proofs/geom/advance')
    run('audit/adversarial/lex6_check.py',cwd=BASE/'audit/adversarial')
    print('OK structural examples and restricted lemmas. The general six-row extremum is not assumed.')
def verify_manifest():
    p=BASE/'MANIFEST.sha256'
    if not p.exists():return
    n=0
    for line in p.read_text('utf8').splitlines():
        h,s=line.split('  ',1);x=(BASE/s).resolve()
        assert BASE in x.parents and digest(x)==h,s
        n+=1
    print('Manifest passed',n,flush=True)
if __name__=='__main__':
    if not __debug__:raise SystemExit('Run without -O')
    verify_manifest()
    if '--structures' in sys.argv:
        structures()
        if '--extended' not in sys.argv:raise SystemExit(0)
    family()
    if '--extended' in sys.argv:extended()
    print('\nOK construction proofs and exact payoffs. No exhaustive upper bound is assumed.')
