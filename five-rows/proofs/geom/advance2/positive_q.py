"""Small structural pattern check for m=15, D=12 and q in (1,3,4).

No numerical solver and no claim about the coverage of the upstream search.
Input files work/d15/m15d12q*p*.txt, labels 0 through e in hexadecimal.
"""
from itertools import combinations
from pathlib import Path
from collections import Counter
ROOT=Path(__file__).resolve().parents[3]
V=frozenset(range(15))

def parse(q,p,line):
    fields=line.split()
    u=12-2*q
    assert len(fields)==19 and fields[:4]==['u',str(u),'p',str(p)]
    columns=[tuple(map(int,t.split(',')))for t in fields[4:]]
    assert all(0<=b<=a<2**u and not b&~a for a,b in columns)
    F=[];E=[];odd=set()
    for j in range(u):
        f=frozenset(i for i,(a,b)in enumerate(columns)if a>>j&1)
        e=frozenset(i for i,(a,b)in enumerate(columns)if b>>j&1)
        assert (len(f),len(e))==((4,0)if j<p else(5,2))
        F.append(f);E.append(e)
        for t in combinations(f,3):
            if j<p or len((f-set(t))&e)==1:
                odd.symmetric_difference_update([frozenset(t)])
    return columns,F,E,odd

def six_core(F,odd,a,b,p,t):
    A=frozenset(a);B=frozenset(b)
    C=A|B|{p,t}
    assert len(F)>=4 and len(C)==6
    assert {z for z in odd if z&C}=={frozenset(z)for z in combinations(C,3)}
    assert A|B|{p} in F and A|B|{t} in F
    assert A|{p,t} in F and B|{p,t} in F

def check(q,p,line):
    columns,F,E,odd=parse(q,p,line)
    Z=V-set().union(*odd)
    if q==1:
        assert p==2
        six_core(F,odd,{3,4},{5,6},7,8)
        assert 0 in Z
        return 'one edge'
    if q==4:
        assert p==2
        A=frozenset((9,10));B=frozenset((11,12))
        six_core(F,odd,A,B,13,14)
        for f,e in zip(F[2:],E[2:]):
            assert e==A or e==B
        return 'four edges'
    assert q==3
    Z={x for x in V if not columns[x][0]}
    z=len(Z)
    d=sum(k-1 for k in Counter(columns[x]for x in V-Z).values())
    if 2*z+d>5*q:return f'budget z={z},d={d}'
    assert p==0 and Z==set(range(7))
    R={frozenset((9,10)),frozenset((11,13)),frozenset((12,14))}
    assert set(F)=={a|b|{s}for a,b in combinations(R,2)for s in (7,8)}
    assert all(len(w&e)==1 for w in R for f,e in zip(F,E)if w<=f)
    return 'single suspension'

if __name__=='__main__':
    if not __debug__:raise SystemExit('keep assertions enabled')
    for q in (1,3,4):
        for p in range(0,13-2*q,2):
            f=ROOT/'work'/'d15'/f'm15d12q{q}p{p}.txt'
            lines=f.read_text(encoding='utf-8').splitlines()
            checks=Counter()
            for i,line in enumerate(lines,1):
                k=check(q,p,line)
                checks[k]+=1
                if q==3:print('  q,p,line',q,p,i,k)
            print(f.name,len(lines),dict(sorted(checks.items())))
    print('OK')

