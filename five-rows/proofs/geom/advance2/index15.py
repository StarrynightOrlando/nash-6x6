"""Recheck coverage of the given 15-label q=0 tables by three tests.

This routine does not run the producer and does not replace the proof of
the producer's coverage. Run twisted.py independently for the finite
geometric exclusion used by the second test.
"""
from pathlib import Path
from collections import Counter,defaultdict
import sys
from classify import shape,parse
from twisted import row_tests
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/'audit'/'adversarial'))
import chain15

def category(line,twist):
    result=chain15.base(chain15.parse(line))
    if result:return result
    if twist:return 'two adjacent pairs'
    u=shape(parse(line))
    assert u,line
    (a,b),(c,d)=u
    Y=(a|set().union(*b))&(c|set().union(*d))
    assert len(Y)==1 and Y&(a|c)
    return 'two suspensions'

def run():
    for suffix in ('txt','reps'):
        T=dict(row_tests(suffix))
        for p in range(0,13,2):
            src=ROOT/'work'/'d15'/f'm15d12q0p{p}.{suffix}'
            if not src.exists() and suffix=='reps':continue
            lines=src.read_text(encoding='utf-8').splitlines()
            data=defaultdict(list)
            for i,l in enumerate(lines,1):
                data[category(l,T.get((p,i)))].append(i)
            print(src.name,len(lines))
            for k in sorted(data):
                print(' ',k,len(data[k]),data[k] if suffix=='reps'else '')
    print('OK')

if __name__=='__main__':
    if not __debug__:raise SystemExit('keep assertions enabled')
    run()
