"""Group signed unselected-facet masks up to reordering rows and vertices.
Exploratory reporting. Every merge is justified by a complete incidence
word comparison; no structural inference from hash collisions.
"""
from collections import Counter
from itertools import combinations as choices
from pathlib import Path
import sys
def parse(l):
    z=l.split();u,p=int(z[1]),int(z[3]);x=[tuple(map(int,a.split(','))) for a in z[4:]]
    assert all(b&~a==0 and a<1<<u for a,b in x)
    signs=tuple(1 if j<p//2 or p<=j<(u+p)//2 else -1 for j in range(u))
    w=tuple(tuple(0 if not a&(1<<j) else -1 if b&(1<<j) else 1 for j in range(u)) for a,b in x)
    return u,p,signs,w
def colors(values):
    t={a:i for i,a in enumerate(sorted(set(values)))}
    return tuple(t[a] for a in values)
def canon(u,p,sg,w):
    typ=tuple(2 if j<p else 1 for j in range(u));m=len(w)
    def rec(rs,vs):
        while True:
            v=colors([(vs[i],tuple(sorted((rs[j],a) for j,a in enumerate(col) if a))) for i,col in enumerate(w)])
            r=colors([(rs[j],tuple(sorted((v[i],w[i][j]) for i in range(m) if w[i][j]))) for j in range(u)])
            if (r,v)==(rs,vs):break
            rs,vs=r,v
        if len(set(rs))==u:
            order=sorted(range(u),key=lambda j:rs[j])
            return tuple(typ[j] for j in order),tuple(sign[j] for j in order),tuple(sorted(tuple(col[j] for j in order)for col in w))
        _,j=min((num,h) for h,num in Counter(rs).items() if num>1)
        return min(rec(rs[:i]+(max(rs)+1,)+rs[i+1:],vs) for i,s in enumerate(rs) if s==j)
    out=[]
    for e in (1,-1):
        sign=tuple(x*e for x in sg)
        out.append(rec(colors(list(zip(typ,sign))),(0,)*m))
    return min(out)
def features(u,p,sg,w):
    v=range(len(w))
    seen=Counter()
    for a in w:
        h=sum(x!=0 for x in a);j=sum(x==-1 or (k<p and x==1) for k,x in enumerate(a))
        seen[(h,j)]+=1
    match=Counter()
    for i,j in choices(v,2):
        a,b=w[i],w[j]
        if tuple(map(bool,a))==tuple(map(bool,b)) and any(a):
            match[sum(x!=y for x,y in zip(a,b))]+=1
    return tuple((k,h,s) for (k,h),s in sorted(seen.items())),tuple(sorted(match.items()))
if __name__=='__main__':
    for x in sys.argv[1:]:
        p=Path(x); reps={};stat=Counter();n=0
        for l in p.read_text().splitlines():
            n+=1
            t=parse(l);c=canon(*t)
            if c not in reps:
                reps[c]=l;stat[features(*t)]+=1
        print(p.name,n,'representatives',len(reps),'profiles',len(stat),stat.most_common(2),flush=True)
        p.with_suffix('.reps').write_text(''.join(l+'\n' for l in reps.values()),encoding='ascii')
