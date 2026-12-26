from radon import *

def prepare(F):
    n=len(F); U=(1<<11)-1
    cl=[sum(1<<j for j,x in enumerate(F) if x&c==x) for c in range(2048) if c.bit_count()==6]
    cl=[q for q in cl if q.bit_count()>=3]
    assert all(sum(c>>i&1 for c in cl)<=2 for i in range(n))
    hs=[sum(1<<j for j,f in enumerate(F) if f&i==0) for i in range(2048)]
    def partitions(s):
        t=U^s; a=(t-1)&t
        while a:
            if a<t^a:yield hs[a]|hs[t^a]
            a=(a-1)&t
    def feasible(m):
        b=n-m.bit_count()-40
        if b<0:return False
        c=[x&~m for x in cl if (x&~m).bit_count()>2]
        if not c:return True
        w=sum(x.bit_count()-2 for x in c)
        if w>2*b:return False
        h=0; d=0
        for x in c:
            d|=x&h; h|=x
        if w>b+d.bit_count():return False
        if w<=b:return True
        r=min(c,key=lambda x:((x&d).bit_count(),-x.bit_count()))
        if w==2*b:
            if (r&d).bit_count()<r.bit_count()-2:return False
            return any(feasible(m|sum(a)) for a in choose((1<<j for j in bits(r&d)),r.bit_count()-2))
        return any(feasible(m|sum(a)) for a in choose((1<<j for j in bits(r)),r.bit_count()-2))
    return partitions,feasible

def test(case,sa,sb):
    F=facets(case[0]); n=len(F)
    partitions,feasible=prepare(F)
    # Mandatory color cuts are unordered partitions with both parts nonempty.
    pa=list(partitions(asmask(sa)));pb=list(partitions(asmask(sb)))
    assert len(pa)==len(pb)==127
    a=[x for x in pa if feasible(x)]
    b=[x for x in pb if feasible(x)]
    assert a and b
    c=sum(1 for x in a for y in b if feasible(x|y))
    print("facets",n,"triple",sa,"allows",len(a),"triple",sb,"allows",len(b),"pairs",c)
    assert c==0
if __name__=="__main__":
    if not __debug__:raise SystemExit("Run with assertions enabled")
    c0,c1=source()
    test(c0,"013","156")
    test(c1,"138","18a")
