"""Small certificate checker of the 6 x n extension exclusion.
Run with py check_lift.py. Optional --inputs rechecks the generating samples.
"""
from pathlib import Path
import gzip
import json
import sys
from collections import Counter
import support_lift as lib
from itertools import combinations as choose

home=Path(__file__).resolve().parent
project=home.parents[1]

def matrix_set(path):
    """Only for linking the abstract claim to a concrete sample."""
    from single import det
    obj=json.loads(path.read_text(encoding="utf-8-sig"))
    K=[r+[1] for r in obj['K']]
    G=obj['G']
    assert len(K)==len(G)==lib.V.bit_count()
    assert all(len(r)==6 for r in K) and all(len(r)==4 for r in G)
    def table(A,sets):
        tab={t:det([A[a.bit_length()-1] for a in lib.bits(t)]) for t in sets}
        assert all(tab.values())
        return {t:1 if x>0 else -1 for t,x in tab.items()}
    y=table(K,lib.W6)
    g=table(G,lib.W4)
    B={f for f in lib.W5 if len({lib.parity(f,a)*y[f|a] for a in lib.bits(lib.V^f)})==1}
    P={f for f in lib.W5 if len({lib.parity(f,a)*g[f^a] for a in lib.bits(f)})==1}
    return B&P,B,P,y

def verify(S,covers,n,src=None):
    assert len(S)==n*n+4
    assert all(f in lib.W5 for f in S)
    assert all(any(a&f for f in S) for a in lib.bits(lib.V))
    known=lib.kclose(S)
    P,H=lib.possible_gale(S)
    U,bonus=lib.candidates(S,P,known)
    O,adj=lib.signed_graph(U,known)
    ix={y*v:i for i,(y,v) in enumerate(O)}
    assert len(ix)==len(O)
    if src:
        T,F,P0,orientation=matrix_set(src)
        assert T==S and H<=P0<=P
        assert known
        assert len({orientation[k]*v for k,v in known.items()})==1
    # A partition may cover a superset of the states active in a branch.
    masks=[]
    for groups in covers:
        assert groups and all(groups)
        target=(n+6)*(n*n+2)//6
        assert len(S)+len(bonus)+len(groups)<=target+1
        covered=0
        for g in groups:
            assert len(g)==len(set(g))
            z=sum(1<<ix[v] for v in g)
            for x in lib.bits(z):
                assert (adj[x.bit_length()-1] & z)==(z^x)
            covered|=z
        masks.append(covered)
    whole=(1<<len(O))-1
    if n==6:
        assert masks==[whole]
        branches=1
    else:
        assert n==8
        entries=lib.support_options(P,H)
        branches=len(entries)
        assert branches
        # The state is relevant exactly when its 6-set contains an actual
        # positive 5-set outside the anchors, for an admissible table.
        state_at={f:sum(1<<i for i,(y,v) in enumerate(O) if f&y==f) for f in P-S}
        for p in entries:
            required=0
            for f in p-S:required|=state_at[f]
            assert any(required&~q==0 for q in masks)
    raw=len(S)+len(bonus)+max(map(len,covers))
    return (len(known),len(P),len(H),len(U),len(O),len(bonus),branches,len(covers),raw//2*2)

def run():
    if not __debug__:raise SystemExit('Run without -O.')
    detail='--detail' in sys.argv
    inputs='--inputs' in sys.argv
    lib.configure(6)
    anchors=json.loads((home/'anchors.json').read_text())
    groups=json.loads((home/'anchor_cliques.json').read_text())
    assert set(anchors)==set(groups)
    assert sorted(anchors)==['w%04d'%j for j in range(1,len(anchors)+1)]
    hist=Counter()
    for name in sorted(anchors):
        src=project/'search'/'real'/'supports40'/(name+'.json') if inputs else None
        row=verify(set(anchors[name]),[groups[name]],6,src)
        if detail or name in ('w0001','w0004'):print(name,*row,flush=True)
        hist[row[-1]]+=1
    print('6x6',len(anchors),'anchor families, upper bounds N:',dict(sorted(hist.items())),flush=True)
    lib.configure(8)
    data=json.loads(gzip.decompress((home/'anchor8.json.gz').read_bytes()))
    src=project/'certificates'/'high8_record.stellar.json' if inputs else None
    row=verify(set(data['S']),data['cover'],8,src)
    print('6x8',*row,flush=True)
    assert len(anchors)==81 and max(hist)<=76 and row[-1]<=154
    print('OK: 81 six-column anchors and one eight-column anchor')

if __name__=='__main__':run()

