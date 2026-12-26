"""Reproduce the 15-label extension test.
Windows usage in this directory: py -B replay_extension.py --jobs 4
Use --checkpoint to skip shell generation or --smoke for four short chunks only.
No use of the network. The formal proof does not depend on proof byte identity.
"""
import argparse,concurrent.futures,hashlib,os,shutil,subprocess,sys,time
from pathlib import Path
from horizon import verify

def main():
 assert __debug__ and sys.maxsize>2**32
 ap=argparse.ArgumentParser()
 ap.add_argument('--jobs',type=int,default=4,choices=range(1,5))
 ap.add_argument('--checkpoint',action='store_true')
 ap.add_argument('--smoke',action='store_true')
 ap.add_argument('--zig')
 args=ap.parse_args()
 here=Path(__file__).resolve().parent
 os.chdir(here); root=here.parents[2]
 out=here/'replay_tmp';out.mkdir(exist_ok=True)
 zig=args.zig or root/'tmp'/'cc'/'ziglang'/'zig.exe'
 if not Path(zig).is_file() and not args.zig:zig=shutil.which('zig')
 if not zig:raise RuntimeError('Provide a local Zig compiler using --zig')
 env=os.environ.copy()
 env.update(TEMP=str(out),TMP=str(out),RUP_DLL=str(out/'rup_dll.dll'),
            ZIG_GLOBAL_CACHE_DIR=str(here.parent/'zig-global'),ZIG_LOCAL_CACHE_DIR=str(here.parent/'zig-local'))
 started=time.time()
 def compile_c(src,outname,dll=False):
  command=[zig,'cc','-O3','-UNDEBUG','-march=native',src]
  if dll:command.append('-shared')
  subprocess.run(command+['-o',out/outname],env=env,check=True)
 compile_c('rup_dll.c','rup_dll.dll',True)
 if args.checkpoint or args.smoke:
  path=here/'shell14.txt'
 else:
  compile_c('shell.c','shell.exe')
  for q,k,num in [(12,26,2426),(14,37,15955)]:
   path=out/f'shell{q}.txt'
   print('recomputing shell front end',q,flush=True)
   with path.open('wb') as f:subprocess.run([out/'shell.exe',str(q),str(k)],stdout=f,env=env,check=True)
   assert len(path.read_text().splitlines())==num
 lines=path.read_text().splitlines()
 assert len(lines)==15955
 expected=verify(lines,14,74)
 print('front-end SHA256 (LF)',hashlib.sha256(('\n'.join(lines)+'\n').encode()).hexdigest(),flush=True)
 if args.smoke:lines=lines[:8]
 size=128 if not args.smoke else 2
 def process(start):
  p=out/f'input_{start:05d}.txt';v=out/f'proof_{start:05d}.txt'
  subset=lines[start:start+size]
  p.write_text('\n'.join(subset)+'\n',encoding='ascii')
  with v.open('wb') as f:
   subprocess.run([sys.executable,'-B','proof_batch.py',p],env=env,stdout=f,check=True)
  result=[s.split() for s in v.read_text().splitlines() if s and s[0].isdigit()]
  assert len(result)==len(subset)
  for t,l in zip(result,subset):
   assert len(t)==6 and t[2]=='RUP' and len(t[5])==64 and int(t[3])>=1
   assert int(t[0])==int(l.split()[1]) and int(t[1])==len(l.split())-2
  return result
 totals=[];additions=0
 with concurrent.futures.ThreadPoolExecutor(args.jobs) as pool:
  for rows in pool.map(process,range(0,len(lines),size)):
   totals.extend(rows);additions+=sum(int(t[3]) for t in rows)
   print('replayed',len(totals),'of',len(lines),'additions',additions,'sec',round(time.time()-started,1),flush=True)
 if not args.smoke:assert len(totals)==15955 and {int(t[0]) for t in totals}==expected
 print('SMOKE ONLY' if args.smoke else 'PASS full rank-three phase',len(totals),additions,flush=True)
if __name__=='__main__':main()
