"""Even-even swap construction in six rows. Original exact checks here;
the cyclic count itself is due to von Stengel and Ickstadt et al.
Run py -B certificates/six.py 6 --write
"""
from fractions import Fraction as R
from pathlib import Path
from itertools import combinations as choose
from collections import Counter
import json,sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'checks'))
from independent import certify
def matrices(n):
    assert n>=6 and n%2==0
    A=[[R(2)+R((-1)**((j^1)+1),(j^1)-(i^1)) for j in range(6,n+6)] for i in range(6)]
    B=[[R(2)+R((-1)**i,j-i) for j in range(6,n+6)] for i in range(6)]
    return A,B
def check(n,output=False):
    a,b=matrices(n)
    matches,left,right=certify(a,b)
    def odd(q):
        return all((y-x)%2 for x,y in zip(q,q[1:]))
    f={x for x in choose(range(n+6),6)
       if odd([j for j in range(n+6) if j not in x]) and odd(sorted(i^1 for i in x))}
    R0=tuple(range(6));C0=tuple(range(6,n+6))
    supports={tuple(sorted([i for i in range(6) if i not in p['rows']]+[j+6 for j in p['columns']]))
              for p in matches}
    assert supports==f-{R0} and len(f)==len(matches)+1==(n+6)*(n*n+2)//6
    print('6 x',n,'N',len(f),'real',len(matches),'by size',dict(Counter(len(e['rows']) for e in matches)),left,right,flush=True)
    obj=dict(A=a,B=b,row_labels=R0,column_labels=C0,N=len(f),selected=sorted(f),equilibria=matches,
             indexing='zero-based row and column supports, omitted probabilities zero')
    if output:
        p=ROOT/'certificates'/f'swap6x{n}.json'
        with p.open('w',encoding='utf-8',newline='\n') as g:
            json.dump(obj,g,default=str,indent=2);g.write('\n')
    return obj
if __name__=='__main__':
    if not __debug__:raise SystemExit('Run with assertions enabled')
    for n in [int(k) for k in sys.argv[1:] if k!='--write'] or [6]:
        check(n,'--write' in sys.argv)
