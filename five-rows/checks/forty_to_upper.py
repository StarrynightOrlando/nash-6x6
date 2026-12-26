"""Independent final counting bound via all 20+20 subfamilies.
Input is the unmerged output of exhaustive paircheck.cpp (not first-hit mode).
Every actual 42 selected facets would give 21*21 different 40-sets
on a single labeled table. Relabeling is not used in this test.
"""
from pathlib import Path
from collections import defaultdict, Counter
from itertools import combinations as choose
import sys
def verify(path):
    groups=defaultdict(set)
    rows=0
    with Path(path).open('rb') as f:
        for line in f:
            a=line.split();m=int(a[0]);y=int(a[1]);faces=tuple(map(int,a[2:m+2]))
            assert 40<=m<=56 and len(set(faces))==m
            assert len(a)==m+3 and len(a[-1])==330 and set(a[-1])<=set(b'?-+')
            assert y.bit_count()==40 and (y>>m)==0
            assert all(f.bit_count()==5 and 1<=f<2048 for f in faces)
            ordered=tuple(sorted(faces))
            lookup={f:i for i,f in enumerate(ordered)}
            x=sum(1<<lookup[f] for j,f in enumerate(faces) if (y>>j)&1)
            assert x.bit_count()==40
            groups[ordered].add(x);rows+=1
    print('input',rows,'distinct labeled facet tables',len(groups),'distinct table-selection pairs',sum(map(len,groups.values())))
    assert groups
    hist=Counter(map(len,groups.values()))
    print('maximum number of distinct 40-sets for one table',max(hist))
    print('histogram',sorted(hist.items()))
    # If any table gets 441 hits, a possible 42-set consists of two
    # index classes of size 21. Every one of its 42 members then belongs to
    # exactly 420 of those 441 different deletion pairs. A safe extra check.
    for T,S in groups.items():
        if len(S)<441:continue
        possible=(1<<len(T))-1
        while True:
            eligible={x for x in S if not x&~possible}
            if len(eligible)<441:break
            old=possible
            possible=sum(1<<i for i in range(len(T))
                         if sum((x>>i)&1 for x in eligible)>=420)
            assert possible&~old==0
            if possible.bit_count()<42:break
            if old==possible:raise AssertionError(('unresolved table',T))
    print('OK no 42-set possible under full coverage of 40-pair projections')
if __name__=='__main__':
    if not __debug__:raise SystemExit('Run with assertions enabled')
    verify(sys.argv[1] if len(sys.argv)>1 else 'work/completed40.txt')
