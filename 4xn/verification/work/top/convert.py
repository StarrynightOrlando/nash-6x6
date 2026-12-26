import subprocess,lzma,hashlib,ast,re,math
from pathlib import Path
from fractions import Fraction
from itertools import combinations as choose
from concurrent.futures import ThreadPoolExecutor
P=Path('tmp')
src=P/'neighborly12.xz'
def det(a):
 if len(a)==1:return a[0][0]
 if len(a)==2:return a[0][0]*a[1][1]-a[0][1]*a[1][0]
 return sum((-1)**i*x*det([b[:i]+b[i+1:] for b in a[1:]]) for i,x in enumerate(a[0]) if x)
def exact(l):
 no,y=l.split(':')
 X=[]
 for part in re.findall(r'\[([^\[\]]+)\]',y):
  r=list(map(Fraction,part.split(',')))
  d=math.lcm(*(x.denominator for x in r))
  X.append([int(x*d) for x in r]+[d])
 assert len(X)==12
 S=[]
 for A in choose(range(12),4):
  h=[(-1)**k*det([X[j][:k]+X[j][k+1:] for j in A]) for k in range(5)]
  side=[sum(x*y for x,y in zip(X[i],h)) for i in range(12) if i not in A]
  if max(side)<0 or min(side)>0:S.append(sum(1<<j for j in A))
 assert len(S)==54
 return int(no),S
def do(i):
 subprocess.run(['tmp/hull.exe',f'tmp/points{i}',f'tmp/f{i}',f'tmp/ex{i}'],check=True)
if __name__=='__main__':
 assert hashlib.sha256(src.read_bytes()).hexdigest()=='e9e2df2ce2ca38bf848ac67dba6ecd4ff32ee72575f7e243c7948496e6d3864b'
 jobs=[];h=hashlib.sha256()
 with ThreadPoolExecutor(5) as pool, lzma.open(src) as f:
  for i in range(12):
   with open(P/f'points{i}','wb') as out:
    for _ in range(50000):
     line=f.readline()
     if not line:break
     h.update(line);out.write(line)
   jobs.append(pool.submit(do,i))
  assert not f.read(1)
  for j in jobs:j.result()
 print(h.hexdigest(),flush=True)
 with open(P/'bases.txt','w') as dst:
  ids=set()
  for i in range(12):
   for l in open(P/f'f{i}'):
    idx=int(l.split(' ',1)[0]);ids.add(idx);dst.write(l)
   for l in open(P/f'ex{i}'):
    idx,S=exact(l);ids.add(idx);print(idx,*S,file=dst)
  assert len(ids)==556061
  i,a=(P/'unresolved374225.facets.txt').read_text().split(':')
  S=[sum(1<<j for j in f) for f in ast.literal_eval(a)]
  assert len(set(S))==54 and int(i) not in ids
  print(int(i),*S,file=dst)
  print('count',len(ids)+1,'max',max(ids))
