"""A combinatorial test on six rows of size five with 3+2 Gale signs.
No convexity solver or external data. The six ordinary labels have degree 3
and distinct incidence columns. Three further labels form a doubled triangle
of pairs. Incidence of marked pairs at every column is checked first, then
the necessary signs of all projected equators. Cases with every majority
ordinary are excluded by the parity of the two helper vertices in that row.
"""
from itertools import combinations as choose,product
from collections import Counter
import json
ROWS=range(6)
KEYS=range(9)
EXTRA=(6,7,8)
HEAVY=[set(EXTRA)-{r//2+6} for r in ROWS]
def example():
    cnt=Counter()
    for pat in choose(list(choose(ROWS,3)),6):
        cnt['a']+=1
        if any(sum(r in t for t in pat)!=3 for r in ROWS):continue
        cnt['b']+=1
        fs=[tuple(sorted(a|{x for x in ROWS if r in pat[x]})) for r,a in enumerate(HEAVY)]
        pairs=Counter(e for F in fs for e in choose(F,2))
        options=[]
        for F in fs:
            unique=[e for e in choose(F,2) if pairs[e]==1]
            if len(unique)>1:break
            opts=unique or [e for e in choose(F,2) if e[0]<6]
            options.append(opts)
        if len(options)!=6:continue
        cnt['c']+=1
        for minus in product(*options):
            cnt['d']+=1
            rest=pairs.copy();rest.subtract(minus)
            if any(n%2 for n in rest.values()):continue
            cnt['e']+=1
            for v in product((-1,1),repeat=5):
                sig=(1,)+v
                if any(sum(sig[j] for j in ROWS if i in minus[j]) for i in KEYS):continue
                cnt['f']+=1
                if any(sum(sig[j]*(-1)**len(set(minus[j])&set(e)) for j in ROWS
                           if set(e)<=set(fs[j]) and e!=minus[j]) for e in pairs):continue
                cnt['g']+=1
                yield fs,minus,sig
    print('counters',dict(sorted(cnt.items())))
if __name__=='__main__':
    out=0
    for hit in example():
        if out<3:print('hit',hit)
        out+=1
    print('remaining',out)
    if out:raise AssertionError('open sign pattern')
