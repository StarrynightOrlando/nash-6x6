"""Independent check of local stage inputs, including exact fallback on near supports."""
from pathlib import Path
from hashlib import sha256
from itertools import permutations
from ast import literal_eval
import argparse, re
from math import lcm
from fractions import Fraction

def strict(line, masks):
    body=line.split(':')[1]
    X=[]
    for block in re.findall(r'\[([^\[\]]+)\]',body):
        v=list(map(Fraction,block.split(',')))
        den=lcm(*(x.denominator for x in v))
        X.append([int(x*den) for x in v]+[den])
    assert len(X)==12 and all(len(r)==5 for r in X)
    signs={}
    for p in permutations(range(5)):
        signs[p]=(-1)**sum(x>y for i,x in enumerate(p) for y in p[i+1:])
    for mask in masks:
        row=[X[i] for i in range(12) if mask>>i&1]
        a,b,c,d=row
        h=[0]*5
        for (u,v,w,x,y),eps in signs.items():
            h[y]+=eps*a[u]*b[v]*c[w]*d[x]
        sides=[sum(x*y for x,y in zip(row,h)) for i,row in enumerate(X) if not mask>>i&1]
        assert min(sides)>0 or max(sides)<0

def check(root, pending):
    assert __debug__
    sums={s.split()[1].split('/')[-1]:s.split()[0] for s in (root/'SHA256SUMS-4x8.txt').read_text().splitlines()}
    for n,key in [('unresolved374225.facets.txt','unresolved374225.facets.txt'),('neighborly12.xz','neighborly12_4inscribed.txt.xz')]:
        assert sha256((root/n).read_bytes()).hexdigest()==sums[key]
    sid,unresolved=(root/'unresolved374225.facets.txt').read_text().split(':')
    assert int(sid)==374225
    unresolved={sum(1<<int(v) for v in f) for f in literal_eval(unresolved)}
    ids=set()
    extra=set(map(int,pending.read_text().split()))
    todo={}
    with (root/'bases.txt').open() as bases:
        for line in bases:
            i,text=line.split(' ',1)
            i=int(i)
            assert i not in ids
            ids.add(i)
            if i==374225:
                assert set(map(int,text.split()))==unresolved
            if i in extra:
                todo[i]=list(map(int,text.split()))
    assert set(todo)==extra and 374225 in ids and len(ids)==556062
    ids.remove(374225)
    ident=''.join(str(i)+'\n' for i in sorted(ids)).encode()
    assert sha256(ident).hexdigest()==sums['neighborly12_4inscribed.exact.facets.bin.ids']
    content=sha256()
    for i in range(12):
        with (root/f'points{i}').open('rb') as src:
            for line in src:
                content.update(line)
                label=int(line.split(b':',1)[0])
                ids.remove(label)
                if label in todo:
                    strict(line.decode(),todo.pop(label))
    assert content.hexdigest()==sums['neighborly12_4inscribed.txt']
    assert not todo and not ids
    print('Checksums matched for archive, decoded split points, sorted exact facet IDs and unresolved input.')
    print('Unresolved record 374225 matches its supplied facet table.')
    print('Exact fallback support tests passed for',len(extra),'records')

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--root',type=Path,default=Path('../top/tmp'))
    ap.add_argument('--pending',type=Path,default=Path('pending.txt'))
    args=ap.parse_args()
    check(args.root,args.pending)
