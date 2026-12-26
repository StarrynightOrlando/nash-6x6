"""Independent local geometry filters for q=0 signed records, m=15.
Exploration only. The input is a relaxation and a surviving table is not a game.
"""
from pathlib import Path
from itertools import combinations
from collections import Counter,defaultdict
ROOT=Path(__file__).resolve().parents[2]

def parse(line):
    f=line.split()
    n,p=int(f[1]),int(f[3]);V=frozenset(range(len(f)-4))
    cols=[tuple(map(int,c.split(','))) for c in f[4:]]
    rows=[frozenset(i for i in V if cols[i][0]>>j&1) for j in range(n)]
    odd=set()
    for j,r in enumerate(rows):
        if j<p:
            assert len(r)==4
            odd.symmetric_difference_update(r-{i} for i in r)
        else:
            assert len(r)==5
            for i,k in combinations(r,2):
                if ((cols[i][1]^cols[k][1])>>j)&1:
                    odd.symmetric_difference_update([r-{i,k}])
        assert all(len(t)==3 for t in odd)
    E={frozenset((x,y)) for x,y in combinations(V,2) if not (cols[x][0]&~cols[y][0]) or not (cols[y][0]&~cols[x][0])}
    return V,cols,rows,odd,E,p

def base(data,show=False):
    V,cols,rows,odd,E,p=data
    # A link containing a closed triangular surface must consist of
    # that whole surface. Ordered tests use only actual 32 rows.
    for e in E:
        triangles=[r-e for r in rows[p:] if e<=r]
        deg=Counter(frozenset((u,v)) for t in triangles for u,v in combinations(t,2))
        if all(v==2 for v in deg.values()) and deg and set.union(set(),*triangles)!=V-e:
            return 'closed proper surface'
    for x in V:
        others=[y for y in V-{x} if frozenset((x,y)) in E]
        for a,b in combinations(others,2):
            e=frozenset((a,b))
            if not any(e<=t for t in odd):
                return 'universal on an even sphere'
    if set.union(set(),*odd)!=V:
        return 'even vertex figure'
    for e in E:
        a,b=e
        if all(((e-{b})|t in odd)==((e-{a})|t in odd)
               for t in map(frozenset,combinations(V-e,2))):
            return 'parity and inclusion'
    return None
if __name__=='__main__':
    for path in sorted((ROOT/'work/d15').glob('m15d12q0p*.txt')):
        lines=path.read_text().splitlines()
        if not lines:continue
        print(path.name,Counter(base(parse(line)) for line in lines))
        path=path.with_suffix('.reps')
        vals=[parse(line) for line in path.read_text().splitlines()]
        names=[i for i,v in enumerate(vals) if not base(v)]
        print('  surviving original representative indices',len(names),names)
