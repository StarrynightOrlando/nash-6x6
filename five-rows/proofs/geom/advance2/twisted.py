"""Exact necessary-condition check for two linked pairs in a 15-vertex K.

No solver, geometry library, or nonstandard Python modules.  Python >=3.10.
Run py -B twisted.py for the abstract obstruction and the input patterns.
Run py -B twisted.py --abstract to skip reading the input patterns.
The proof and the normalization of the labels are in the article.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, product, permutations
from pathlib import Path
import sys

def bits(x):
    while x:
        b=x&-x
        yield b
        x-=b

def code(V):
    return sum(1<<i for i in V)

def sub(q):
    return ''.join(format(i,'x') for i in sorted(q))

def row_tests(suffix="reps"):
    """No 4:1 minority is assigned a name in this test."""
    root=Path(__file__).resolve().parents[3]
    v=frozenset(range(15))
    for p in (0,2,6):
        src=root/'work'/'d15'/f'm15d12q0p{p}.{suffix}'
        for i,line in enumerate(src.read_text(encoding='utf-8').splitlines(),1):
            fields=line.split()
            assert fields[:4]==['u','12','p',str(p)] and len(fields)==19
            cols=[tuple(map(int,t.split(','))) for t in fields[4:]]
            P=[x for x,y in cols]
            assert all(x and 0<=y<=x<4096 and y&~x==0 for x,y in cols)
            active=[];odd=set()
            for j in range(12):
                f=frozenset(i for i,x in enumerate(P) if x>>j&1)
                g=frozenset(i for i,(x,y) in enumerate(cols) if y>>j&1)
                assert (len(f),len(g))==((4,0) if j<p else (5,2))
                active.append(f)
                for t in combinations(f,3):
                    if j<p or len((f-set(t))&g)==1:
                        odd.symmetric_difference_update([frozenset(t)])
            pairs=[(x,y) for x,y in permutations(v,2) if (P[x]&~P[y])==0]
            def fits(s,t,c,a,x,b,y):
                A={a,x};B={b,y}
                if not all(frozenset(q) in active[p:] for q in
                           (A|{s,t,c},B|{s,t,c},A|B|{s},A|B|{t})):return False
                for q in (A|{c,y},B|{c,x}):
                    if not any(q<=f for f in active):return False
                core={s,t,c,a,x,b,y}
                for i in (a,x,b,y):
                    if any(i in z and not z<=core for z in odd):return False
                return {x,c,b} in odd and {y,c,a} in odd
            out=[]
            for (a,x),(b,y) in combinations(pairs,2):
                if len({a,x,b,y})<4:continue
                st=[next(iter(f-{a,x,b,y})) for f in active[p:] if {a,x,b,y}<=f]
                if len(st)!=2:continue
                s,t=sorted(st)
                for c in sorted(v-{s,t,a,x,b,y}):
                    if fits(s,t,c,a,x,b,y):
                        out.append((s,t,c,a,x,b,y))
            if out:yield (p,i),out

@lru_cache(None)
def disks(boundary,k):
    """Properly 3-colored triangular disks on a given colored boundary.
    Polygon positions 0,...,n-1 are fixed. Interior labels are numbered
    consecutively by their discovery in the recursion, starting at n.
    A two-vertex side of a cut is an empty disk with no interior label.
    """
    n=len(boundary)
    if n==2:return (((),()),) if not k else ()
    if any(x==y for x,y in zip(boundary,boundary[1:]+boundary[:1])):return ()
    third=3-boundary[0]-boundary[1]
    result=[]
    if k:
        # Expose the third vertex of the triangle at boundary edge 0,1.
        order=(0,n,*range(1,n),*range(n+1,n+k))
        for f,colors in disks((boundary[0],third,*boundary[1:]),k-1):
            # Original edge 0,1 may not be used again.
            if any(0 in t and 2 in t for t in f):continue
            r=tuple(tuple(order[i]for i in t) for t in f)
            result.append((((0,1,n),*r),(third,*colors)))
    for h in range(2,n):
        if boundary[h]!=third:continue
        for j in range(k+1):
            left=disks((boundary[0],*boundary[h:]),j)
            right=disks(tuple(boundary[1:h+1]),k-j)
            il=(0,*range(h,n),*range(n,n+j))
            ir=(*range(1,h+1),*range(n+j,n+k))
            for (f,a),(g,b) in product(left,right):
                r=tuple(tuple(il[i]for i in t) for t in f)
                s=tuple(tuple(ir[i]for i in t) for t in g)
                result.append((((0,1,h),*r,*s),(*a,*b)))
    return tuple(result)

def spheres():
    """Core labels s,t,b,b',c are 0,1,2,3,4.  Exterior labels are 5..12.
    Labels a,a' are 13,14.  Colors are 0,1,2,3.  The value -1 at b'
    allows either 0 or 1 independently in each incident tetrahedron.
    """
    H=(0,1,2)
    for i in range(9):
        for j in range(9-i):
            k=8-i-j
            if j<k:continue   # possible interchange of s,t
            for u,v,w in product(disks(H,i),disks(H,j),disks(H,k)):
                S={code(t) for t in [(0,1,4),(0,2,3),(1,2,3)]}
                P=[0,1,2,3,2];Q=[0,1,2,-1,3]
                for (faces,colors),ids,cp,cq in [
                    (u,[0,1,2],(0,1,2),(0,1,2)),
                    (v,[0,3,4],(0,3,2),(0,1,3)),
                    (w,[1,3,4],(1,3,2),(1,0,3))]:
                    order=ids+list(range(len(P),len(P)+len(colors)))
                    S.update(code(order[x] for x in t) for t in faces)
                    P.extend(cp[x] for x in colors)
                    Q.extend(cq[x] for x in colors)
                assert len(S)==22 and len(P)==len(Q)==13
                assert all(f.bit_count()==3 for f in S)
                counts=Counter(e for f in S for e in edge_masks(f))
                assert len(counts)==33 and set(counts.values())=={2}
                yield (i,j,k),S,(P,Q)

def edge_masks(f):
    return (a|b for a,b in combinations(bits(f),2))

PAIR_A=code([13,14])
PAIR_B=code([2,3])
CORE=PAIR_A|code(range(5))

def enumerate_balls(S,palettes):
    """Only triangle incidences, common boundary, and local colors are used.
    All candidates include the prescribed boundary and may be relaxed
    pseudomanifolds.  Every genuine pair of balls occurs in the search.
    """
    cells=[];supports=[];triangles={};opts=[]
    edge_cells=defaultdict(int)
    cellid=defaultdict(int)
    boundary_edges={e for f in S for e in edge_masks(f)}
    def triangle(side,t):
        key=(side,t)
        if key not in triangles:
            triangles[key]=len(opts)
            opts.append(0)
        return triangles[key]
    opened=0
    for side,pal in enumerate(palettes):
        for t in sorted(S):opened|=1<<triangle(side,t)
        for tet in combinations(range(13),4):
            C={pal[i]for i in tet}
            if len(C)!=4:continue
            if -1 in C and not {2,3}<=C:continue
            f=code(tet)
            b=1<<len(cells)
            cells.append((side,f))
            cellid[side,f]=b
            incident=0
            for x in bits(f):
                k=triangle(side,f^x)
                opts[k]|=b
                incident|=1<<k
            supports.append(incident)
            for e in edge_masks(f):edge_cells[side,e]|=b
    conflicts=[]
    for side,f in cells:
        forbid=cellid[1-side,f]
        for e in edge_masks(f):
            if e not in boundary_edges:forbid|=edge_cells[1-side,e]
        conflicts.append(forbid)
    patterns=set()
    fixed=[(f|PAIR_A)&CORE for f in S if f&PAIR_B]
    nodes=leaves=0
    def search(opened,available,chosen):
        nonlocal nodes,leaves
        nodes+=1
        if not opened:
            leaves+=1
            key=fixed.copy()
            for cell in bits(chosen):
                side,f=cells[cell.bit_length()-1]
                if f&PAIR_B:key.append((f&CORE)|(1<<(13+side)))
            patterns.add(tuple(sorted(key)))
            return
        best=len(cells)+1
        for t in bits(opened):
            current=opts[t.bit_length()-1]&available
            size=current.bit_count()
            if not size:return
            if size<best:best=size;branch=current
            if best==1:break
        for f in bits(branch):
            index=f.bit_length()-1
            faces=supports[index]
            nxt=available&~conflicts[index]
            for t in bits(opened&faces):
                nxt&=~opts[t.bit_length()-1]
            assert not nxt&f
            search(opened^faces,nxt,chosen|f)
    search(opened,(1<<len(cells))-1,0)
    return patterns,nodes,leaves

def exchange(mask,rev):
    switch={2:13,3:14,13:2,14:3}
    if rev:switch.update({0:1,1:0})
    assert not mask&~CORE
    return code(switch.get(x,x)for x in (b.bit_length()-1 for b in bits(mask)))

def run():
    print('triangular disks', [len(disks((0,1,2),i)) for i in range(9)])
    counts=Counter();nodes=Counter();leaves=Counter();spectra=defaultdict(set)
    for split,S,pal in spheres():
        a,b,c=enumerate_balls(S,pal)
        counts[split]+=1
        nodes[split]+=b
        leaves[split]+=c
        spectra[split]|=a
    H=set().union(*spectra.values())
    print('interior counts    spheres    nodes    leaves   distinct multisets')
    for key in sorted(counts):
        print(key,counts[key],nodes[key],leaves[key],len(spectra[key]))
    print('total',sum(counts.values()),sum(nodes.values()),sum(leaves.values()),len(H))
    assert sum(counts.values())==135 and len(H)==291
    for rev in (False,True):
        G={tuple(sorted(exchange(v,rev)for v in key))for key in H}
        print('swap s,t',rev,'intersection',len(G&H))
        assert not G&H
    if '--abstract' not in sys.argv:
        found=[]
        for (p,j),out in row_tests():
            found.append((p,j))
            print(p,j,'s,t,c,a,ap,b,bp',' '.join(''.join(format(x,'x')for x in q)for q in out))
        print('applicable representatives',len(found))
    print('OK')

if __name__=='__main__':
    if not __debug__:raise SystemExit('keep assertions enabled')
    run()
