"""Only the face family on K, the complement table on G, and K restrictions
are needed for the transfer test. G contraction counts are diagnostic only.
"""
from exchange import Check, source, cyclic, bitset, bits, choose, Path, json
from anti import rows as altered
from collections import Counter


def bound_case(ck,q):
    # All data from G used in the test is in ck.Gpos.
    a,b,c,d=tuple(1<<j for j in q)
    U=a|b|c|d;C=a|b;D=c|d
    G=ck.Gpos
    F0=ck.Kfac
    S=F0&G
    z={bitset(J):set() for h in range(5) for J in choose(q,h)}
    for f in S:z[f&U].add(f&~U)
    # First-side facet tables after the corresponding operations.
    KD={f for f,signs in ck.K.items() if not f&D and
        len({s for i,s in signs.items() if not ((D>>i)&1)})==1}
    KC={f^C for f in F0 if f&C==C}
    KCD={f^C for f in KD if f&C==C}
    X={f for f in S if not f&D}
    Y={f^C for f in S if f&C==C}
    T={x|b for x in z[d] if x|b in (KD&G)-X}
    R={x|c for x in z[a|c|d] if x|c in KC-Y}
    H=X|T
    A=Y|R
    B=z[a|b]|z[a|d]
    # The structural sufficient conditions, not just the numerical bound.
    assert not (z[c] or z[b|c|d] or z[a|c] or z[b|d])
    assert not (z[b]&z[d] or z[a|b|c]&z[a|c|d] or z[a|b]&z[a|d])
    assert all(x|b in KD&G for x in z[d])
    assert all(x|a|b|c in F0 for x in z[a|c|d])
    assert all(x|a|b in KD for x in z[a|d])
    assert len(z[b|c])+len(z[c|d])<=2*len(z[a|b])
    remain=len(S)-len(H)-len(A)
    assert H<=KD&G and A<=KC and B<=KCD
    assert remain<=len(B)
    for sets in (A,B):
        occupied=Counter(f|(1<<i) for f in sets for i in bits((ck.full^C)^f))
        if ck.d==6:assert max(occupied.values(),default=0)<=2
    if ck.d==5 and ck.n==6:assert len(B)<=9 or len(A)<=13
    if ck.d==6:assert len(A)%2==0 or len(B)%2==0
    return (len(S),len(H),len(A),len(B),remain,len(KD&G),len(T),len(R))


def run():
    for n in (6,8,10,12):
        # The second configuration uses different G coordinates and has
        # lower counts on actual contractions, with the same marked sets.
        for maker in (source,altered):
            ck=Check(maker(n),validate=False)
            q=ck.V[-4:];t=bound_case(ck,q)
            c=len(ck.g[bitset(q[:2])])
            assert t[:4]==(n*n+2*n-8,18 if n==6 else n*n-2*n-8,2*n+2,8 if n==6 else 2*n-2)
            assert t[4]==t[3] and t[5]==t[1]
            assert c==(2*n+2 if maker==source else 2*n)
            print('five',n,maker.__name__,'S,H,A,B,residual,D,TD,TC',t,'actual C',c)
    for n in (6,8):
        ck=Check(cyclic(n),validate=False)
        t=bound_case(ck,ck.V[-4:])
        assert t[1]+t[2]+t[3]==t[0]
        print('six',n,'S,H,A,B,residual,D,TD,TC',t)
    print('All checks passed')


if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    run()
