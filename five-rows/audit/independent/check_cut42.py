"""Verify short 42-set obstructions by direct cut enumeration.
py -B check_cut42.py FILE.rows [FILE.cuts.json]. No triangulation code.
"""
from pathlib import Path
import json,sys
from itertools import product
from functools import lru_cache

def verify(line,witness):
    n,*faces,mask=map(int,line.split())
    assert len(set(faces))==len(faces)==n and 42<=n<=56
    assert mask>0 and mask>>n==0 and mask.bit_count()==42
    assert all(f.bit_count()==5 and 0<f<2048 for f in faces)
    selected=[[k for k in range(11) if (f>>k)&1] for j,f in enumerate(faces) if (mask>>j)&1]
    @lru_cache(None)
    def cuts(t):
        assert 0<t<2048 and t.bit_count()==3
        core=[i for i in range(11) if (t>>i)&1]
        other=[i for i in range(11) if i not in core]
        support=[[j for j in f if j in other] for f in selected]
        choices=[]
        for signs in product([-1,1],repeat=8):
            d=dict(zip(other,signs))
            if any(len({d[x] for x in r})!=2 for r in support):continue
            assignment={}
            for j in other:
                swaps=sum(x>j for x in core)
                assignment[t+(1<<j)]=d[j]*(-1)**swaps
            choices.append(assignment)
        assert choices
        return choices
    def implied(path):
        assert len(path)>=2
        value=1
        for a,b in zip(path,path[1:]):
            assert a!=b and a.bit_count()==b.bit_count()==4
            vals={z[a]*z[b] for z in cuts(a&b)}
            assert len(vals)==1
            value*=vals.pop()
        return value
    if set(witness)=={'cycle'}:
        p=witness['cycle'];assert len(p)>=3 and implied(p+[p[0]])==-1
        return 0
    assert set(witness)=={'triple','paths'}
    t=witness['triple'];conditions=[]
    for p in witness['paths']:
        assert p[0]&p[-1]==t
        conditions.append((p[0],p[-1],implied(p)))
    assert conditions
    for z in cuts(t):
        assert any(z[a]*z[b]!=v for a,b,v in conditions)
    return 1
def check(path,proof):
    lines=path.read_text(encoding='ascii').splitlines()
    cases=json.loads(proof.read_bytes())
    assert isinstance(cases,list) and len(lines)==len(cases)
    h=sum(verify(a,w) for a,w in zip(lines,cases))
    print('OK',len(cases),'rows verified,',len(cases)-h,'direct cycles and',h,'blocked triple lists.')
if __name__=='__main__':
    if not __debug__:raise SystemExit('Run with assertions enabled')
    p=Path(sys.argv[1]);check(p,Path(sys.argv[2]) if len(sys.argv)>2 else p.with_suffix('.cuts.json'))
