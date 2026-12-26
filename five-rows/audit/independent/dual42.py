"""Independent, short signed cycle certificates for the few Radon survivors."""
from itertools import combinations as choose
from collections import defaultdict,deque
from pathlib import Path
import json,sys

FULL=(1<<11)-1
def entries(mask):
    while mask:
        yield mask&-mask
        mask&=mask-1

def show(mask):
    return ''.join(format(x.bit_length()-1,'x') for x in entries(mask))

def allowed(fs):
    # For a triple T, candidate assignments on [11] - T represented by
    # positive side mask.  Both sides must be transversals of fs.
    transversals={x for x in range(1,FULL) if all(x&f for f in fs)}
    result={}
    for t in range(1,FULL):
        if t.bit_count()!=3:continue
        v=FULL^t
        parity=sum(x for x in entries(v) if (t&(x-1)).bit_count()%2)
        result[t]=[h^parity for h in transversals if not h&t and v^h in transversals]
        assert result[t]
    return result

def forced(cuts):
    neighbors=defaultdict(list)
    for t,assignments in cuts.items():
        for i,j in choose(entries(FULL^t),2):
            bit={(a&(i|j)).bit_count()%2 for a in assignments}
            if len(bit)==1:
                b=next(iter(bit))
                neighbors[t|i].append((t|j,b))
                neighbors[t|j].append((t|i,b))
    return neighbors

def shortest(nbr):
    best=[]
    for root in sorted(nbr):
        wave=deque([(root,0,[root])]);seen={(root,0)}
        while wave:
            u,p,path=wave.popleft()
            if best and len(path)>=len(best):break
            for v,w in nbr[u]:
                q=p^w
                if v==root and q==1:
                    best=path
                    break
                if (v,q) not in seen:
                    seen.add((v,q))
                    wave.append((v,q,path+[v]))
    return best

def check(fs,path):
    # Verify a cycle straight from the selections; do not rely on the graph.
    assert len(path)>=3
    prod=1
    for x,y in zip(path,path[1:]+path[:1]):
        t=x&y
        assert t.bit_count()==3 and x.bit_count()==4 and y.bit_count()==4
        a,b=x^t,y^t
        w=FULL^t;signs=set()
        c=(w-1)&w
        while c:
            if all((c&f) and ((w^c)&f) for f in fs):
                flip=(c&(a|b)).bit_count()+(t>>(a.bit_length())).bit_count()+(t>>(b.bit_length())).bit_count()
                signs.add((-1)**flip)
            c=(c-1)&w
        assert len(signs)==1
        prod*=next(iter(signs))
    assert prod==-1

def selections(src):
    for line in Path(src).read_text().splitlines():
        n,*F,z=map(int,line.split())
        assert len(F)==n and z.bit_length()<=n
        yield [F[u.bit_length()-1] for u in entries(z)]
def solve(path):
    out=[]
    for k,S in enumerate(selections(path)):
        P=shortest(forced(allowed(S)))
        if P:
            check(S,P)
            print(k,'cycle',len(P),*map(show,P),flush=True)
        else:
            print(k,'no direct signed cycle',flush=True)
        out.append(P)
    bad=sum(not a for a in out)
    print('rows',len(out),'without certificate',bad)
    dest=Path(path).with_suffix('.cycles.json')
    dest.write_text(json.dumps(out)+'\n')
    return bad
if __name__=='__main__':
    if not __debug__:raise SystemExit('Run with assertions enabled')
    raise SystemExit(solve(sys.argv[1] if len(sys.argv)>1 else 'radon42_preview.rows'))
