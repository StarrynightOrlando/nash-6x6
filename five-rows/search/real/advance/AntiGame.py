"""Generate and independently verify the altered five-row polar/Gale inputs.
For n>8 direct support enumeration can be slow. The all-n argument is the article.
"""
from pathlib import Path
from math import lcm
import json
import sys
import anti
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import recover

def check(n,export=False):
    data=anti.rows(n)
    h=lcm(*(x[1] for x in data['K']))
    assert all(x[1]>0 for x in data['K'])
    # An affine chart. Clear a single common denominator on the point set.
    data['K']=[[x[j]*(h//x[1]) for j in (0,2,3,4,5)] for x in data['K']]
    data['G']=[list(v) for v in data['G']]
    out=recover.check(data)
    if export:
        p=Path(__file__).parent/('anti_game_%d.json'%n)
        p.write_text(json.dumps(out,default=str,indent=2)+'\n',encoding='utf-8')
    return out


if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    nums=[int(s) for s in sys.argv[1:] if not s.startswith('--')]
    for n in nums or [6]:
        print('Checking',n,flush=True)
        check(n,'--export' in sys.argv)

