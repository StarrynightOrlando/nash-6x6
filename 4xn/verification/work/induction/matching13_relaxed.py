"""Exhaust the four necessary stars in the matching case, m=13, s=3.

No solver, floating point, or catalogue. Labels A,B are the two single
restorers. P,Q,R restore ef,eg,fg. The three missing pairs e,f,g are
ab,cd,hk. The two unused labels are u,v.
No adjacency rule on three restorers is used.
"""
from itertools import permutations

def orders(pair):
    return pair, pair[::-1]

def blocks(*parts):
    for p in permutations(parts):
        yield ''.join(p)

def cone(apices, path):
    return {''.join(sorted((x,y,z))) for x in apices for y,z in zip(path,path[1:])}

def lists(i):
    if i in 'AB':
        e, anchor, middle, tail = (('ab','cBd','R','PQ') if i=='A'
                                  else ('cd','aAb','Q','PR'))
        for x,y in orders('hk'):
            for rest in blocks(x+middle+y, *tail, 'u', 'v'):
                path=anchor+rest+anchor[0]
                yield cone(e,path)
    else:
        e, pair, hub, other = (('ab','AP','cBd','R') if i=='Q'
                               else ('cd','BP','aAb','Q'))
        for u,v in orders('uv'):
            for short in blocks(*pair,u):
                for center in orders(hub):
                    for long in blocks(center,other,v):
                        yield cone(e,'h'+short+'k') | cone('hk',e[0]+long+e[1])

def star(i, triangles):
    assert len(triangles)==20
    # For F sorted, require signs chi(F minus F[r]) = (-1)^r * eps_F.
    todo=[[''.join(sorted(i+t)).replace(x,'') for x in sorted(i+t)]
          for t in sorted(triangles)]
    chi={todo[0][0]:1}
    while todo:
        for j,faces in enumerate(todo):
            known=[r for r,t in enumerate(faces) if t in chi]
            if known: break
        assert known
        eps=chi[faces[known[0]]]*(-1)**known[0]
        for r,t in enumerate(faces):
            prior=chi.setdefault(t,eps*(-1)**r)
            assert prior==eps*(-1)**r
        del todo[j]
    return ({j:frozenset(t.replace(j,'') for t in triangles if j in t)
             for j in 'ABQR' if j!=i}, chi)

def count():
    names='ABQR'
    cand={i:[star(i,T) for T in lists(i)] for i in names}
    sizes=[len(cand[i]) for i in names]
    assert sizes==[240,240,144,144]
    # Extend compatible partial choices. The first sign is free up to reversal.
    states=[({}, {})]
    totals=[]
    for i in names:
        nxt=[]
        for links,chi in states:
            for loc,signs in cand[i]:
                if any(loc[j]!=links[j][i] for j in links):continue
                common=chi.keys() & signs.keys()
                assert common or not links
                products={chi[t]*signs[t] for t in common}
                if len(products)>1:continue
                mult=next(iter(products),1)
                nxt.append((links|{i:loc},chi|{t:mult*s for t,s in signs.items()}))
        states=nxt
        totals.append(len(states))
    return sizes,totals

if __name__=='__main__':
    sizes,totals=count()
    print('Star candidates A B Q R', *sizes)
    print('Compatible prefixes A AB ABQ ABQR', *totals)
    if totals != [240,27936,10240,0]:
        raise RuntimeError("Unexpected prefix counts")

