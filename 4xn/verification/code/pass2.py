from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess,sys,time
k=int(sys.argv[1])
D=Path('data')/f'screen{k}'
def run(p):
 with p.open('rb') as inp,p.with_suffix('.res').open('wb') as out,p.with_suffix('.stat').open('wb') as log:
  subprocess.run(['tmp/orient.exe',str(k)],stdin=inp,stdout=out,stderr=log,check=True)
with ThreadPoolExecutor(10) as ex:list(ex.map(run,sorted(D.glob('*.txt'))))
