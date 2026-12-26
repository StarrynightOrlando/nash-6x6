"""Independent checks of the 7-core obstruction.
Triangular disks by gluing bicolored cycles, balls by separate frontiers.
All test results are necessary-condition checks only.
"""
from itertools import combinations as choose, product, permutations
from collections import Counter,defaultdict
from functools import lru_cache
from time import process_time

def graph_connected(edges):
    start=next(iter(edges))[0]
    seen={start}
    for it in range(len(edges)+1):
        before=len(seen)
        for x,y in edges:
            if x in seen or y in seen:seen.update((x,y))
        if before==len(seen):break
    return all({x,y}<=seen for x,y in edges)

@lru_cache(None)
def links(B,C,must):
    """Alternating Hamiltonian cycles with the prescribed bipartition."""
    first=min(B)
    result=[]
    for b,c in product(permutations(B-{first}),permutations(C)):
        if c[0]>c[-1]:continue
        b=(first,)+b
        edges=tuple((k,c[j]) for j in range(len(c)) for k in (b[j],b[(j+1)%len(b)]))
        if not must or (0,0) in edges:result.append(edges)
    return tuple(result)

@lru_cache(None)
def neighbors(na,nb,required):
    """AB edges in a balanced sphere. Class B is ordered by neighborhoods."""
    target=sum(required)
    B=range(nb)
    profiles=[list(frozenset(z) for z in choose(B,count) if i or 0 in z)
              for i,count in enumerate(required)]
    good=[]
    for mat in product(*profiles):
        cols=[tuple(i for i in range(na) if j in mat[i]) for j in B]
        if min(map(len,cols))<2 or cols[1:]!=sorted(cols[1:]):continue
        assert sum(map(len,cols))==target
        good.append(mat)
    return good

@lru_cache(None)
def rename_choices(n):
    return tuple((0,*p) for p in permutations(range(1,n)))

def orbit(tris,sets):
    # Relabel only interior vertices, within their own colors.
    colors=[None]*sum(len(s) for s in sets)
    for a,s in enumerate(sets):
        for i in s:colors[i]=a
    perms=[]
    for p in product(*map(lambda s:rename_choices(len(s)),sets)):
        perms.append(tuple(tuple(sets[i][v] for v in u) for i,u in enumerate(p)))
    answer=min(tuple(sorted((pa[i],pb[j],pc[k]) for i,j,k in tris)) for pa,pb,pc in perms)
    assert answer[0]==(0,1,2)
    return tuple(frozenset(t) for t in answer[1:]),tuple(colors[3:])

@lru_cache(None)
def catalog(n):
    if n==0:return (((frozenset((0,1,2)),),()),)
    spheres=set()
    v=n+3
    for sizes in product(range(2,(v-2)//2+1),repeat=3):
        if sum(sizes)!=v:continue
        na,nb,nc=sizes
        sets=[];used=3
        for j,sz in enumerate(sizes):
            sets.append((j,*range(used,used+sz-1)))
            used+=sz-1
        for d in product(range(2,min(nb,nc)+1),repeat=na):
            if sum(d)!=v-2 or tuple(sorted(d[1:]))!=d[1:]:continue
            for left,right in product(neighbors(na,nb,d),neighbors(na,nc,d)):
                options=[links(left[i],right[i],not i) for i in range(na)]
                for L in product(*options):
                    edges=Counter(e for arc in L for e in arc)
                    if any(r!=2 for r in edges.values()):continue
                    tris=[(k,x,y) for k,arc in enumerate(L) for x,y in arc]
                    # Original AB and AC pairs are in two triangles by construction.
                    # Require circle links at B and C, and connectedness.
                    if not all(graph_connected([(i,k+na) for i,j,k in tris if j==b]) for b in range(nb)):continue
                    if not all(graph_connected([(i,j+na) for i,j,k in tris if k==c]) for c in range(nc)):continue
                    if not graph_connected([(i,j+na) for i,j,k in tris]):continue
                    spheres.add(orbit(tris,sets))
    return tuple(spheres)

if __name__=='__main__':
    tic=process_time()
    print([len(catalog(n)) for n in range(9)],'cpu',round(process_time()-tic,3))


def parts(t,n):
    return tuple(frozenset(z) for z in choose(sorted(t),n))

def configurations():
    # Keep both orders of the two final disks. This deliberately uses
    # no symmetry between the named tips s,t.
    for triple in product(range(9),repeat=3):
        if sum(triple)!=8:continue
        for ds in product(*(catalog(n) for n in triple)):
            # Labels 0,1 = s,t. Labels 2,3 = b,b'. Label 4 = c.
            # Labels 13,14 = a,a', respectively (not in the sphere).
            sph=[frozenset(t) for t in ((0,1,4),(0,2,3),(1,2,3))]
            ordinary=[0,1,2,3,2]
            cut=[0,1,2,-1,3]
            for (fs,col),boundary,c1,c2 in zip(ds,
                    ((0,1,2),(0,3,4),(1,3,4)),
                    ((0,1,2),(0,3,2),(1,3,2)),
                    ((0,1,2),(0,1,3),(1,0,3))):
                ren=boundary+tuple(range(len(ordinary),len(ordinary)+len(col)))
                sph.extend(frozenset(ren[v] for v in f) for f in fs)
                ordinary.extend(c1[v] for v in col)
                cut.extend(c2[v] for v in col)
            assert len(set(sph))==len(sph)==22 and len(ordinary)==len(cut)==13
            assert set(Counter(e for t in sph for e in parts(t,2)).values())=={2}
            yield triple,frozenset(sph),ordinary,cut


def fills(boundary,colors):
    """Generate all connected fillings on one side. No assumption on the other."""
    vertices=range(13)
    cellfaces={}
    joins=defaultdict(set)
    for t in choose(vertices,4):
        palette={colors[v] for v in t}
        if -1 in palette:
            if not any((palette-{-1})|{s}==set(range(4)) for s in (0,1)):continue
        elif len(palette)!=4:continue
        cell=frozenset(t)
        cellfaces[cell]=parts(cell,3)
        for face in cellfaces[cell]:joins[face].add(cell)
    # Open boundary triangles need one incident cell, while new interior
    # triangles need two. Once a target is attained it may never be exceeded.
    blocked=defaultdict(int)
    used=set()
    needed=set(boundary)
    occurrence=Counter()
    target=defaultdict(lambda:2,{t:1 for t in boundary})
    def recurse():
        if not needed:
            yield frozenset(used)
            return
        best=None
        for t in needed:
            opts=[x for x in joins[t] if not blocked[x] and x not in used]
            if not opts:return
            if best is None or len(opts)<len(best):
                best=opts
                if len(best)==1:break
        for x in best:
            used.add(x)
            for face in cellfaces[x]:
                occurrence[face]+=1
                if occurrence[face]==target[face]:
                    needed.remove(face)
                    for b in joins[face]:blocked[b]+=1
                else:needed.add(face)
            yield from recurse()
            for face in cellfaces[x]:
                if occurrence[face]==target[face]:
                    needed.add(face)
                    for b in joins[face]:blocked[b]-=1
                else:needed.remove(face)
                occurrence[face]-=1
            used.remove(x)
    return list(recurse())


def audit(limit=30):
    tic=process_time()
    left=set()
    n=Counter();trees=Counter()
    cap=(13,14)
    cset=frozenset((0,1,2,3,4,13,14))
    def restrict(t):return tuple(sorted(t&cset))
    def relevant(t):return bool(t&{2,3})
    for split,sph,ordinary,cut in configurations():
        edge0={e for t in sph for e in parts(t,2)}
        first=fills(sph,ordinary)
        second=fills(sph,cut)
        n[split]+=1
        first2=[(t,{e for f in t for e in parts(f,2)}-edge0) for t in first]
        second2=[(t,{e for f in t for e in parts(f,2)}-edge0) for t in second]
        for (F,A),(G,B) in product(first2,second2):
            if not F.isdisjoint(G) or not A.isdisjoint(B):continue
            key=[restrict(t|set(cap)) for t in sph if relevant(t)]
            for z,faces in zip(cap,(F,G)):
                key.extend(restrict(t|{z}) for t in faces if relevant(t))
            left.add(tuple(sorted(key)))
            trees[split]+=1
        if process_time()-tic>limit:raise TimeoutError(split)
    def opposite(multi):
        swap={0:0,1:1,2:13,3:14,4:4,13:2,14:3}
        return tuple(sorted(tuple(sorted(swap[v] for v in part)) for part in multi))
    right=set(map(opposite,left))
    print('all orders of the disk sizes',dict(sorted(n.items())))
    print('pairs by size',dict(sorted(trees.items())))
    print('total',sum(n.values()),sum(trees.values()),'signatures',len(left),len(right),'common',len(left&right),'cpu',round(process_time()-tic,3))
    assert not left&right
    return left

if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    audit()
