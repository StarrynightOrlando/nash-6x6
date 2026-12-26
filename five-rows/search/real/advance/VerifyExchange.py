"""Independent exact tests for the article. Run py -B VerifyExchange.py.
Includes cases where the stronger signed quartet test fails for EVERY ordering.
"""
from exchange import Check, source, cyclic, fixed, bitset, bits, choose, pairs, Path, json
from itertools import permutations
from active import local_transfer, partial_orders

def twin_orders(ck):
    # For each ordered swap pair all sign disagreements have to be
    # precisely the old row sets that contain one particular other label.
    for b,d in choose(ck.V,2):
        avoid=(1<<b)|(1<<d)
        def anchors(table):
            possible=ck.full^avoid
            for f,z in table.items():
                if f&avoid:continue
                possible &= f if z[b]!=z[d] else ~f
                if not possible:break
            assert possible.bit_count()<=1
            return list(bits(possible))
        for c in anchors(ck.K):
            for a in anchors(ck.G):
                if a!=c:
                    yield a,b,c,d
                    yield a,d,c,b


def metrics(ck,q,check=True):
    (K,G),z,L=ck.report(q)
    a,b,c,d=(1<<j for j in q)
    def f(mask):return sum(u&mask==mask for u in ck.S)
    v=f(c)-f(a|c)
    w=f(a|b)+f(c|d)-f(a|d)-f(b|c)
    A,B=len(z[3]),len(z[9])
    p,q1=[s[0] for s in L]
    weak=K[0] and K[1] and K[3] and G[0] and G[1] and G[3]
    assert all(ck.N<=x+y+r for r,x,y,cd,td,tc in L)
    if weak:
        assert not z[5] and not z[10]
        assert p==v+B-A and q1==v+A-B
    if all(K) and all(G):
        assert v==2*len(z[6])
        assert w==A-B
        assert min(p,q1)==v-abs(w)
        if max(A,B)>=len(z[6]):
            i=0 if p<=q1 else 1
            assert ck.N<=sum(L[i][1:4])
    if check:
        # Reconstruct the reduced support tables via quotient determinant
        # signs, without using the uncontracted sign-defect formula.
        for r,s,T in ((q[1],q[3],L[0]),(q[3],q[1],L[1])):
            C=(q[0],r);D=(q[2],s)
            keep=lambda z:tuple(i for i in ck.V if i not in z)
            for gone,pivot,want in [(D,(),T[1]),(C,C,T[2]),(C+D,C,T[3])]:
                assert len(pairs(keep(gone),ck.d,ck.X,ck.Y,pivot))==want
    return (v,w),L


def direct(ck,p):
    return (len(ck.k[p]),len(ck.g[p]),sum((u&p).bit_count()==1 for u in ck.S),
            len(ck.k[p]-ck.S),len(ck.g[p]-ck.S))


def verify():
    here=Path(__file__).resolve().parent
    original=Check(json.loads((here/'original39.json').read_text()))
    assert not list(twin_orders(original))
    found=direct(original,(1<<7)|(1<<8))
    assert found==(18,14,16,4,4)
    print('Original 40, no twin order, pair (7,8): D,C,X,rK,rG',found)

    fails=Check(json.loads((here/'w0020.json').read_text()))
    a=max(map(len,fails.k.values()));b=max(map(len,fails.g.values()))
    c=max(len(fails.k[p])+len(fails.g[p]) for p in fails.k)
    assert (fails.N,a,b,c)==(40,18,12,28)
    print('Second actual 40: maximum deletion, contraction, common-pair sum',a,b,c)

    for n in (6,8,10):
        base=Check(source(n))
        q=base.V[-4:]
        assert q in set(twin_orders(base))
        m,L=metrics(base,q)
        expected=8 if n==6 else 2*n-2
        assert min(v[0] for v in L)==expected
        print('Strong',n,'N',base.N,'pair data',m,'order',q,'(residual,D,C,CD,gainD,gainC)',L[0])
        if n>8:continue
        obj=json.loads((here/('twin%d.json'%n)).read_text())
        ex=Check(obj)
        assert base.Kfac==ex.Kfac and base.Gpos==ex.Gpos
        valid=list(twin_orders(ex))
        assert valid and q in valid
        assert not any(fixed(ex.V,ex.d,ex.X,ex.Y,x) for x in valid)
        assert metrics(ex,q)==(m,L)
        print('Changed rows',n,'ordered twin counts',len(valid),'no fully aligned quartet, old facet tables unchanged')
        if n==6:
            h=Check(json.loads((here/'partial6.json').read_text()))
            assert h.Kfac==base.Kfac and h.Gpos==base.Gpos
            assert not list(twin_orders(h))
            assert h.ratios(q)==[(True,True,False,True)]*2
            assert metrics(h,q)==(m,L)
            print('Partial exchange only',h.ratios(q),'same residuals')
            u=Check(json.loads((here/'active6c.json').read_text()))
            assert u.Kfac==base.Kfac and u.Gpos==base.Gpos
            assert not list(partial_orders(u)) and not list(twin_orders(u))
            assert local_transfer(u,q)==(14,4,2,8)
            assert u.ratios(q)==[(False,True,True,True),(True,False,True,True)]
            print('Active transfer at selected rows only:',local_transfer(u,q),'no global partial order')

    for n in (6,8):
        ck=Check(cyclic(n))
        q=ck.V[-4:]
        m,L=metrics(ck,q)
        assert min(v[0] for v in L)==(n*n-4)//2
        print('Six rows',n,'N',ck.N,'pair data',m,'reduced',L[0])

    for order,expected in [
        ([10,1,2,3,4,5,6,7,8,9,0,11],(60,24,20,12)),
        ([7,0,1,2,9,4,3,8,5,10,11,6],(32,14,10,6))]:
        obj=cyclic(6)
        obj['K']=[[i**j for j in range(7)] for i in order]
        obj['N']=expected[0]
        ck=Check(obj)
        q=(0,1,2,3)
        assert q in set(twin_orders(ck))
        m,L=metrics(ck,q)
        assert (ck.N,*L[0][1:4])==expected
        assert all(ck.N>sum(t[1:4]) for t in L)
        assert min(t[0] for t in L)<=16
        print('Cannot simply sum three projected counts',order,'N',ck.N,'data',m,'reductions',L)
    # In a six-row cyclic example a quartet may pass every K test or every
    # Gale test individually, but no disjoint choice of C,D within that
    # quartet gets the requisite sum of actual smaller counts.
    c=Check(cyclic(6))
    for q,desired in (((1,2,3,4),(True,False)),((3,0,5,2),(False,True))):
        assert tuple(map(all,c.ratios(q)))==desired
        # The full signed quartet property is checked separately on each side.
        from local4 import minor
        w=tuple(i for i in c.V if i not in q)
        def aligned(table,r,gale):
            for k in (1,2,3):
                for f in choose(w,r-k):
                    signs=set()
                    for a in choose(range(4),k):
                        v=minor(table,f+tuple(q[i] for i in a))
                        if gale:v*=(-1)**(sum(a)+int(0 in a and 1 in a)+int(2 in a and 3 in a))
                        signs.add(v)
                    if len(signs)!=1:return False
            return True
        assert (aligned(c.X,7,False),aligned(c.Y,5,True))==desired
        sums=[]
        for S in choose(q,2):
            C=bitset(S);D=bitset(q)^C
            sums.append(len(c.k[D])+len(c.g[C])+len(c.CD(C,D)))
        assert sums==[48,32,56,58,32,48]
        print('One side only',q,desired,'six splits',sums,'original',c.N)
    h=Check(json.loads((here/'one_side.json').read_text()))
    strong6=Check(source(6))
    assert h.Kfac==strong6.Kfac and h.Gpos==strong6.Gpos and h.S==strong6.S
    dmax=max(map(len,h.k.values()));cmax=max(map(len,h.g.values()))
    mx=max(len(h.k[D])+len(h.g[C])+len(h.CD(C,D)) for D in h.k for C in h.g if not C&D)
    assert (dmax,cmax,mx)==(18,12,38)
    print('One-sided 40 with both facet lists unchanged, maxima',dmax,cmax,mx)
    print('All checks passed')


if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    verify()
