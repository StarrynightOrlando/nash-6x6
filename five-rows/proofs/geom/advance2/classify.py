from decomp import *
def components(F):
    rem=set(range(len(F)))
    groups=[]
    while rem:
        q={min(rem)}
        while True:
            n={i for i in rem if any(len(F[i]&F[j])>=3 for j in q)}
            if n==q:break
            q=n
        rem-=q
        groups.append(q)
    return groups
def shape(T):
    if T[0:2] != (12,0):return
    M,R,F,E,H=decompose(T)
    out=[]
    for gr in components(F):
        Y=set().union(*(F[t]for t in gr))
        if len(gr)!=6 or len(Y)!=8:return
        A={x for x in Y if sum(x in F[t]for t in gr)==3}
        if len(A)!=2 or any(len(A&F[t])!=1 for t in gr):return
        pairs={frozenset(Y-A-F[t])for t in gr}
        if len(pairs)!=3 or set().union(*pairs)!=Y-A:return
        if len({frozenset(F[t]) for t in gr})!=6:return
        if any(len(q&E[t])!=1 for q in pairs for t in gr if q<=F[t]):return
        if any(len(q)!=2 for q in pairs):return
        out.append((A,pairs))
    if len(out)!=2:return
    (a,b),(c,d)=out
    if len((a|set().union(*b))&(c|set().union(*d)))!=1:return
    return out
if __name__=='__main__':
    by=defaultdict(list)
    for name,T in allrows():
        out=shape(T)
        if out:
            a,b=out[0];c,d=out[1]
            e=(a|set().union(*b))&(c|set().union(*d))
            k=int(bool(e&a))+int(bool(e&c))
            print(name,sub(a),','.join(sorted(sub(q)for q in b)),sub(c),','.join(sorted(sub(q)for q in d)),sub(e),k)
            by[k].append(name)
    print('total',sum(map(len,by.values())))
    for k,vs in sorted(by.items()):print(k,' '.join(vs))
