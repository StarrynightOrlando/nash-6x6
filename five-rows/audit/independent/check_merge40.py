"""Verify every concrete 11-label permutation. No search and no dependencies."""
from hashlib import sha256
from pathlib import Path
import sys

def require(test,why):
    if not test:raise ValueError(why)
def digest(path):
    data=path.read_bytes()
    return sha256(data).hexdigest(),data.decode('utf-8-sig').splitlines()
def family(line):
    a=line.split()
    if len(a)==40:F=list(map(int,a))
    else:
        n,q=int(a[0]),int(a[1])
        require(40<=n<=56 and 0<=q<2**n and q.bit_count()==40 and len(a) in (n+2,n+3),'source syntax')
        faces=list(map(int,a[2:n+2]))
        require(len(set(faces))==n and all(0<u<2048 and u.bit_count()==5 for u in faces),'invalid full facet list')
        if len(a)==n+3:require(len(a[-1])==330 and set(a[-1])<=set('+-?'),'invalid signs')
        F=[v for j,v in enumerate(faces) if (q//2**j)%2]
    require(len(F)==len(set(F))==40 and all(0<u<2048 and u.bit_count()==5 for u in F),'invalid forty-set family')
    return set(F)
def check(source,classes,certificate):
    h,a=digest(source);g,b=digest(classes)
    proof=certificate.read_text(encoding='ascii').splitlines()
    require(bool(a) and bool(b) and len(proof)==len(a)+3,'incomplete certificate')
    require(proof[:3]==[f'S40-ISO-v1 {len(a)} {len(b)}',h,g],'wrong file hash or count')
    require(all(len(s.split())==40 for s in b),'invalid target row')
    reps=[family(s) for s in b]
    used=set()
    for i,(r,p) in enumerate(zip(a,proof[3:]),1):
        x,y,perm=p.split()
        require(int(x)==i and 1<=int(y)<=len(reps),f'row index {i}')
        require(sorted(perm)==list('0123456789a'),f'not a permutation on input line {i}')
        mapping=[1<<int(d,16) for d in perm]
        image=set()
        for f in family(r):
            new=0
            for v,w in enumerate(mapping):
                if f&(1<<v):new|=w
            image.add(new)
        require(image==reps[int(y)-1],f'incorrect bijection for input line {i}')
        used.add(int(y))
    print(f'OK {len(a)} full relabelings verified, {len(used)} of {len(b)} target rows used')
if __name__=='__main__':
    if len(sys.argv)!=4:raise SystemExit('py -B check_merge40.py completed40.txt classes40_0.txt mapping.cert')
    check(*map(Path,sys.argv[1:]))
