"""Independent check of the matching obstruction using bit signs."""
from itertools import permutations, combinations

labels='ABPQ R ab cd hk uv'.replace(' ','')
names='ABQR'
triples={frozenset(t):i for i,t in enumerate(combinations(labels,3))}
def cone(i,apices,path):
    return {frozenset((i,a,x,y)) for x,y in zip(path,path[1:]) for a in apices}
def specs(i):
    if i in 'AB':
        a,head,r=('ab','cBd','R') if i=='A' else ('cd','aAb','Q')
        others=sorted(set(labels)-set(i+a+head))
        for p in permutations(others):
            path=head+''.join(p)
            t=path.index(r)
            if set((path[t-1],path[(t+1)%10]))==set('hk'):
                yield cone(i,a,path+path[0])
    else:
        a,short,anchor,middle=('ab','AP','cBd','R') if i=='Q' else ('cd','BP','aAb','Q')
        pool=sorted(set(labels)-set(i+a+'hk'))
        for p in permutations(pool):
            q=''.join(p)
            for k in (1,3,5,7):
                if not set(short)<=set(q[:k]):continue
                if middle not in q[k:]:continue
                if anchor not in q[k:] and anchor[::-1] not in q[k:]:continue
                yield cone(i,a,'h'+q[:k]+'k') | cone(i,'hk',a[0]+q[k:]+a[1])
def sig(i,F):
    assert len(F)==20
    # Assign all relative signs with a disjoint-set system over +/- bracket literals.
    # The linear order used here is the reverse of Python string order.
    par={}
    def root(n):
        while par[n]!=n:n=par[n]
        return n
    def merge(a,b):
        x,y=root(a),root(b)
        if x!=y:par[x]=y
    used=0
    for f in F:
        z=[]
        for k,a in enumerate(sorted(f,reverse=True)):
            v=triples[f-{a}]+1
            par.setdefault(v,v);par.setdefault(-v,-v)
            used|=1<<(v-1)
            z.append(v*(-1)**k)
        for u,v in zip(z,z[1:]):
            merge(u,v);merge(-u,-v)
    classes={root(v) for v in par}
    assert len(classes)==2
    r=min(classes)
    plus=sum(1<<(v-1) for v in par if v>0 and root(v)==r)
    assert all(root(v)!=root(-v) for v in par)
    return ({j:frozenset(f for f in F if j in f) for j in names if i!=j},used,plus)

def solve():
    data={i:[sig(i,F) for F in specs(i)] for i in names}
    print('candidates',*(len(data[i]) for i in names))
    cache={}
    for i,j in combinations(names,2):
        for u,(F,x,a) in enumerate(data[i]):
            table={}
            for v,(G,y,b) in enumerate(data[j]):
                if F[j]!=G[i]:continue
                common=x&y
                assert common
                d=(a^b)&common
                if d in (0,common):table[v]=int(bool(d))
            cache[i,j,u]=table
    known=[{}]
    for j in names:
        nxt=[]
        for sub in known:
            if not sub:
                nxt=[{j:(v,0)} for v in range(len(data[j]))]
                continue
            tables=[(cache[i,j,u],s) for i,(u,s) in sub.items()]
            for v in min(tables,key=lambda w:len(w[0]))[0]:
                if not all(v in tb for tb,_ in tables):continue
                parities={tb[v]^s for tb,s in tables}
                if len(parities)==1:nxt.append(sub|{j:(v,parities.pop())})
        known=nxt
        print(j,len(known))
    assert not known
if __name__=='__main__':solve()
