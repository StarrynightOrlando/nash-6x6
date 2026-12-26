"""Short projected-cut certificates for the alternative 42 terminal check.
Only the supplied 42-sets and 11 labels are used. CLI: cutproof42.py INPUT.rows.
The independent verifier, check_cut42.py, does not import this module.
"""
from pathlib import Path
import sys,json
from collections import deque,Counter
from itertools import combinations as choose
from dual42 import FULL,entries,allowed,forced,shortest,check,selections,show

def paths(neighbors,x):
    seen={x:(0,[x])};todo=deque([x])
    while todo:
        a=todo.popleft();bit,path=seen[a]
        for b,w in neighbors.get(a,()):
            v=w^bit
            if b in seen:assert seen[b][0]==v
            else:
                seen[b]=(v,path+[b]);todo.append(b)
    return seen

def blocked(cuts,adj):
    # Forbid an entire triple's list by consequences from other triples.
    cache={}
    best=None
    for t,assignments in cuts.items():
        bypath=[]
        for a,b in choose(entries(FULL^t),2):
            start=t|a;end=t|b
            if start not in cache:cache[start]=paths(adj,start)
            w=cache[start].get(end)
            if w is None:continue
            val,path=w
            kills={c for c in assignments if (c&(a|b)).bit_count()%2!=val}
            if kills:bypath.append((tuple(path),kills))
        left=set(assignments);out=[]
        while left and bypath:
            p,k=max(bypath,key=lambda it:(len(left&it[1]),-len(it[0])))
            if not (left&k):break
            left-=k;out.append(p)
        if not left:
            key=(sum(map(len,out)),len(out),t)
            if best is None or key<best[0]:best=(key,dict(triple=t,paths=out))
    return best and best[1]

def main(path):
    results=[];hist=Counter()
    for i,selected in enumerate(selections(path)):
        assert len(set(selected))==len(selected)==42
        cuts=allowed(selected);nbr=forced(cuts)
        p=shortest(nbr)
        if p:
            check(selected,p);r=dict(cycle=p)
            hist['negative cycle']+=1
            print(i,'cycle',len(p),*map(show,p))
        else:
            r=blocked(cuts,nbr)
            if not r:raise AssertionError(('unresolved projection',i))
            hist['exhausted cut list']+=1
            print(i,'blocked',show(r['triple']),'by',[[show(x) for x in t] for t in r['paths']])
        results.append(r)
    dest=Path(path).with_suffix('.cuts.json')
    dest.write_text(json.dumps(results,indent=2)+'\n',encoding='ascii',newline='\n')
    print('covered',len(results),dict(hist),'unresolved',0)

if __name__=='__main__':
    if not __debug__:raise SystemExit('Run with assertions enabled')
    main(Path(sys.argv[1]))
