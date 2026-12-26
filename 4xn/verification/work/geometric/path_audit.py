"""Independent finite check of the local nine-tetrahedron path implications."""
from itertools import product,combinations
from collections import defaultdict, Counter

def local():
    edges=list(combinations(range(4),2))
    table=defaultdict(set)
    for bits in product([0,1],repeat=6):
        directed={(a,b) if z else (b,a) for (a,b),z in zip(edges,bits)}
        transitive=[]
        for i in range(4):
            tri=set(range(4))-{i}
            fixed=tuple(bool((a,b) in directed) for a,b in combinations(sorted(tri),2))
            if any(all((v,u) in directed for u in tri-{v}) for v in tri):transitive.append((i,fixed))
        if len(transitive)!=2:continue
        a,b=transitive
        table[a].add(b)
        table[b].add(a)
    return table

def solve():
    transitions=local()
    assert len(transitions)==24
    words=set()
    full=0
    def rec(incoming,word):
        nonlocal full
        if len(word)<8:
            for nxt in transitions[incoming]:
                rec(nxt,word+(nxt[0],))
            return
        assert transitions[incoming]
        full+=len(transitions[incoming])
        words.add(word)
    for state in transitions:rec(state,())
    shapes=Counter()
    for word in words:
        cur=list(range(4))
        occ=Counter(cur)
        for t,slot in enumerate(word):
            assert slot not in word[1-t%2:t:2]
            cur[slot]=4+t
            occ.update(cur)
        assert len(occ)==12
        deg=tuple(sorted(x+2 for x in occ.values()))
        assert deg.count(3)==2 and sum(x%2 for x in deg)==4
        shapes[deg]+=1
    all_even=sum(1 for w in product(range(4),repeat=8)
                 if all(v not in w[1-t%2:t:2] for t,v in enumerate(w)))
    print('local flows',full,'allowed words',len(words),'parity words',all_even,'degree lists',len(shapes))
    print('every allowed word passes slot parity and has two degree-3 and four odd edges')
if __name__=='__main__':solve()
