"""Lean 4.12.0, Std only. Run py -B lean/CheckArc.py [--lean path-to-lean].
The driver generates one elementary theorem per small group of determinants.
All numeric assertions are plain Lean decide, with no native_decide or oracle.
Run in a clone of the study to avoid replacing logs. Run times may be long.
"""
from pathlib import Path
from math import comb
import sys,subprocess,os,shutil,json,argparse,hashlib,time,uuid
BASE=Path(__file__).resolve().parents[1]
src=BASE/'lean'
tmp=BASE/'work/lean'
tmp.mkdir(parents=True,exist_ok=True)
LOG=BASE/'logs/kernel'
LOG.mkdir(parents=True,exist_ok=True)
def digest(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def run(source,name,certs,library=False):
    key='\n'.join(digest(x) for x in (src/'FlagSeven.lean',src/'Arc.lean',source))
    text=LOG/(name+'.log')
    token=LOG/(name+'.ok')
    obj=tmp/(name+'.olean')
    if args.resume and token.exists() and text.exists() and (not library or obj.exists()):
        if token.read_text()==key+'\n'+digest(text):return
    rel=os.path.relpath(source,tmp)
    cmd=[str(exe),'-j','1','-M',str(args.max_mb),'--root='+os.path.relpath(source.parent,tmp)]
    fresh=name+'-'+uuid.uuid4().hex+'.olean'
    if library:cmd+=['-o',fresh]
    cmd+=[rel]
    env=os.environ.copy();env['LEAN_PATH']=str(tmp)
    print('checking',name,'theorems',certs,flush=True)
    t0=time.monotonic()
    with text.open('wb') as f:
        p=subprocess.run(cmd,cwd=tmp,env=env,stdout=f,stderr=subprocess.STDOUT,
                         creationflags=(0x08000000|0x40) if os.name=='nt' else 0)
    out=text.read_text('utf-8',errors='replace')
    if p.returncode!=0 or 'error:' in out or 'sorry' in out or 'native' in out or out.count('axiom')!=certs:
        print(out[:2000]);raise RuntimeError(('Lean check failed',name,p.returncode))
    if name!='FlagSeven':
        assert out.count('does not depend on any axioms')==certs
    else:
        assert out.count('does not depend on any axioms')==18 and '[propext, Quot.sound]' in out
    if library:shutil.copyfile(tmp/fresh,obj)
    token.write_text(key+'\n'+digest(text))
    print('passed',name,round(time.monotonic()-t0,2),'seconds',flush=True)
def rows(d,a,lo,hi):
    letter='K' if d==6 else 'G'
    piece=1 if d==6 else 5
    lines=['import Arc','open Seven','set_option maxHeartbeats 24000000','set_option maxRecDepth 8192']
    names=[]
    for i in range(lo,hi,piece):
        name=f'arc{d}_{a}_{i}'
        names.append(name)
        lines.append(f'theorem {name} : check{letter} {a} {i} {min(hi-i,piece)} := by decide')
        lines.append(f'#print axioms {name}')
    tag=f'Translated{d}_{a}_{lo:02}_{hi:02}'
    f=tmp/(tag+'.lean')
    f.write_text('\n'.join(lines)+'\n',encoding='utf-8',newline='\n')
    run(f,tag,len(names))
    return len(names)
def main():
    run(src/'FlagSeven.lean','FlagSeven',19,True)
    run(src/'Arc.lean','Arc',2,True)
    done=[]
    for d in (4,6):
        for a in range(d):
            count=comb(7,a)
            # d=a uses no polynomial rows and was checked in FlagSeven.
            width=5 if d==6 else 25
            for i in range(0,count,width):
                stop=min(i+width,count)
                cases=rows(d,a,i,stop)
                done.append(dict(d=d,a=a,start=i,stop=stop,checks=(stop-i)*comb(d,a),theorems=cases))
    n=sum(v['checks'] for v in done)+comb(7,6)+comb(7,4)
    assert n==2046
    (LOG/'translated.json').write_text(json.dumps(done,indent=2),encoding='utf-8')
    print('OK',n,'translated tests, including',comb(7,6)+comb(7,4),'old-only cases.',flush=True)
if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    ap=argparse.ArgumentParser()
    ap.add_argument('--resume',action='store_true')
    ap.add_argument('--lean')
    ap.add_argument('--max-mb',type=int,default=2250)
    args=ap.parse_args()
    exe=args.lean or shutil.which('lean') or 'lean'
    main()
