"""Fetch public extremal-geometry data, validate and convert to vertex masks."""
import hashlib, gzip, pathlib, concurrent.futures, time, re, math, itertools, functools, sys
from fractions import Fraction
P=pathlib.Path('lit')
P.mkdir(exist_ok=True)
def fetch(name,url):
 import requests
 fn=P/name
 if not fn.exists():
  for i in range(6):
   try:
    r=requests.get(url,timeout=45)
    if r.status_code!=200 and 'firsching-10-' in name:
     import base64
     alt='https://api.github.com/repos/csabamedgyeswork/inscribed-polytopes/contents/results/certificates/d4-n10/types/'+name+'?ref=maxvol-d4-n10-v1'
     j=requests.get(alt,timeout=45).json()
     fn.write_bytes(base64.b64decode(j['content']));break
    r.raise_for_status()
    fn.write_bytes(r.content);break
   except requests.RequestException:
    if i==5: raise
    time.sleep(i+1)
 return fn.read_bytes()
def ten(i):
 name=f'firsching-10-{i:06d}-{i+9999:06d}.txt.gz'
 url='https://raw.githubusercontent.com/csabamedgyeswork/inscribed-polytopes/maxvol-d4-n10-v1/results/certificates/d4-n10/types/'+name
 return gzip.decompress(fetch(name,url)).splitlines()
def convert10():
 with concurrent.futures.ThreadPoolExecutor(5) as ex:
  a=[l for group in ex.map(ten,range(0,162004,10000)) for l in group]
 assert len(a)==162004 and hashlib.sha256(b'\n'.join(a)).hexdigest()=='f7bd3332d9d3746867ac62f90032a9b6545e6a1eb3c94d38bbcb2697c5e5aabf'
 @functools.cache
 def mask(word):
  assert len(set(word))==len(word)==4
  return str(sum(1<<(i-48) for i in word))
 with open('data/ten.txt','w') as out:
  for i,l in enumerate(a):
   print(i,*map(mask,l.split()),file=out)
 print('converted',len(a),'types on 10 vertices')
def points(line):
 no,t=line.split(':')
 X=[]
 for row in re.findall(r'\((.*?)\)',t):
  r=list(map(Fraction,row.split(',')))
  d=math.lcm(*(x.denominator for x in r))
  X.append([int(x*d) for x in r]+[d])
 assert len(X)==11
 return int(no),X
def one(line):
 from scipy.spatial import ConvexHull
 no,X=points(line)
 # Floating point only proposes. Signed minors test every proposed supporting hyperplane.
 hull=ConvexHull([[x/p[4] for x in p[:4]] for p in X])
 out=set()
 def det3(a,b,c):
  return a[0]*(b[1]*c[2]-b[2]*c[1])+a[1]*(b[2]*c[0]-b[0]*c[2])+a[2]*(b[0]*c[1]-b[1]*c[0])
 def det4(a,b,c,d):
  return sum((-1)**j*a[j]*det3(b[:j]+b[j+1:],c[:j]+c[j+1:],d[:j]+d[j+1:]) for j in range(4))
 for f in hull.simplices.tolist():
  rows=[X[i] for i in f]
  h=[(-1)**j*det4(*(v[:j]+v[j+1:] for v in rows)) for j in range(5)]
  tests=[sum(a*b for a,b in zip(h,p)) for i,p in enumerate(X) if i not in f]
  assert min(tests)>0 or max(tests)<0
  out.add(sum(1<<i for i in f))
 assert len(out)==44 # upper bound. All 44 strict tetrahedral supports certify completeness.
 return ' '.join(map(str,[no,*sorted(out)]))
def convert11():
 raw=fetch('neighborly11.txt','https://raw.githubusercontent.com/mo271/polytope-data/main/inscribe/neighborly/neighborly11_4inscribed.txt')
 assert hashlib.sha256(raw).hexdigest()=='6d5b55a60d84831c85d7b0c31dfcc9b347d5a368b74d3533383c478aa1930505'
 a=raw.decode().splitlines()
 assert len(a)==13935
 with concurrent.futures.ProcessPoolExecutor(7) as ex,open('data/eleven.txt','w') as out:
  for l in ex.map(one,a,chunksize=100):print(l,file=out)
 print('converted',len(a),'neighborly types on 11 vertices')
if __name__=='__main__':
 if '11' in sys.argv or len(sys.argv)==1:convert11()
 if '10' in sys.argv or len(sys.argv)==1:convert10()
