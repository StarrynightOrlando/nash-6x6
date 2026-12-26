"""Check the archived input residues and the number of candidate family types.
The first test takes g10.txt from a fresh build. The second needs just the archive.
No first-side search or realizability assumption is used.
"""
from pathlib import Path
import gzip,hashlib,json,re,sys
from collections import defaultdict, Counter
from itertools import combinations, product
import argparse
ROOT=Path(__file__).resolve().parent.parent
DATA=ROOT/'data/upper'
def check_endpoints(src):
    n=400061
    meta=json.loads((DATA/'totals.json').read_bytes())
    normalized=hashlib.sha256(src.read_bytes().replace(b'\r',b'')).hexdigest()
    assert normalized=='9ea8abb4619ac17b8a9aca5898a5372485395daead1ffff4bf198d7ce7bb09ff'
    positions={str(x).encode():bytearray((n+7)//8) for x in range(1024) if x.bit_count()==5}
    with src.open('rb') as r:
        for i,line in enumerate(r):
            byte,index=divmod(i,8)
            assert line.strip() and len(line)<2048
            for f in line.split(): positions[f][byte]|=1<<index
    assert i+1==n
    masks={k:int.from_bytes(b,'little') for k,b in positions.items()}
    def find(line):
        k,*f=line.split();assert len(f)==int(k)
        possible=(1<<n)-1
        for key in f:
            if int(key)<1024: possible &= masks[key]
        assert possible.bit_count()==1
        return possible.bit_length()-1
    for g,p in (('42',6),('40',8)):
        for j in range(p):
            log=gzip.decompress((DATA/g/f'{j}.log.gz').read_bytes()).decode()
            last=log.rsplit('nparents=',1)[1]
            h=int(last.split()[0]);out=int(re.search(r' 10=(\d+) ',last)[1])
            raw=gzip.decompress((DATA/g/f'{j}.txt.gz').read_bytes())
            assert hashlib.sha256(raw).hexdigest()==meta[g][j]['sha256']
            lines=raw.splitlines()
            assert len(lines)==out
            a=find(lines[0]);b=find(lines[-2 if (g,j)==('42',2) else -1])
            assert (b-a+h-2)//(h-1)==(n-1)//(h-1)==p
            assert a%p==b%p==j and h==len(range(j,n,p))
            print('target',g,'class',j,'mod',p,'parents',h,'tables',out,'anchors',a,b)
    print('OK recovered all constant input strides from unique endpoint witnesses.')
def classes():
    with gzip.open(DATA/'classes40.txt.gz','rb') as r:
        rows=[tuple(map(int,line.split()))for line in r]
    profile=defaultdict(list)
    for row,faces in enumerate(rows,1):
        assert len(set(faces))==len(faces)==40
        counts=[0]*11
        both=[[0]*11 for i in range(11)]
        for f in faces:
            assert 0<f<2048 and f.bit_count()==5
            c=[x for x in range(11) if f>>x&1]
            for i in c:
                counts[i]+=1
                for j in c:both[i][j]+=1
        p=[(counts[i],tuple(sorted(zip(counts,both[i])))) for i in range(11)]
        D=tuple(sorted(p))
        sig=[D.index(v) for v in p]
        key=(D,tuple(sorted(tuple(sorted(sig[i] for i in range(11) if f>>i&1))for f in faces)))
        profile[key].append(row)
    assert len(rows)==7806 and [c for c in profile.values() if len(c)>1]==[[1631,1632]]
    def fourth_trace(F):
        neigh=[{i for i,y in enumerate(F) if (x&y).bit_count()==1} for x in F]
        return sum(len(a&b)**2 for a in neigh for b in neigh)
    tr=[fourth_trace(F) for F in rows[1630:1632]]
    assert tr==[9592,9544]
    print('OK pairwise nonisomorphic candidates',len(rows),'profiles',len(profile),'trace values',tr)
def cutexample():
    f=(DATA/'proof42/radon42.rows').read_bytes().splitlines()[0]
    n,*m,p=map(int,f.split())
    F=[v for j,v in enumerate(m) if p>>j&1]
    assert n==56 and len(F)==42
    witnesses=json.loads((DATA/'proof42/radon42.cuts.json').read_bytes())
    a,b,c=witnesses[0]['cycle']
    assert (a,b,c)==(27,83,90)
    out=[]
    for x,y in ((a,b),(b,c),(c,a)):
        t=x&y
        outside=[j for j in range(11) if not t>>j&1]
        products=Counter()
        for signs in product((-1,1),repeat=len(outside)):
            z=dict(zip(outside,signs))
            if not all(len({z[i] for i in outside if v>>i&1})==2 for v in F):continue
            def det_sign(h):
                j=(h^t).bit_length()-1
                return z[j]*(-1)**((t>>(j+1)).bit_count())
            products[det_sign(x)*det_sign(y)]+=1
        assert len(products)==1
        out.append(next(iter(products.items())))
    assert out==[(-1,6),(1,2),(1,2)]
    print('OK worked example',out,'with input masks',F)
if __name__=='__main__':
    if not __debug__:sys.exit('Assertions are required.')
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--parents',type=Path,help='g10.txt from the ten-vertex parent generation')
    args=ap.parse_args()
    classes();cutexample()
    if args.parents:check_endpoints(args.parents)
