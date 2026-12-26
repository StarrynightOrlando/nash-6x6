"""Rebuild Lean arithmetic certificates for the classic 6-by-6 lower bound."""
from pathlib import Path
from fractions import Fraction
from math import lcm,gcd,comb
import json
HERE=Path(__file__).resolve().parent
a=json.loads((HERE.parent/'certificates/swap6x6.json').read_bytes())
def pay(row):
    scaled=[27720*(Fraction(v)-1) for v in row]
    assert all(r>=0 and r.denominator==1 for r in scaled)
    return [int(v) for v in scaled]
def weights(z,pkey,idx):
    values=list(map(Fraction,z[pkey]))
    assert len(values)==len(z[idx]) and all(x>0 for x in values) and sum(values)==1
    den=lcm(*(x.denominator for x in values));w=[0]*6
    for i,v in zip(z[idx],values):
        assert not w[i]
        w[i]=int(v*den)
    assert gcd(*w)==1
    return w
def literal(x):
    return json.dumps(x,separators=(',',':'))
def source():
    original=(HERE/'Integer39.lean').read_text('utf8')
    out=original[:original.index('def A : Mat')].replace('FiveRows','SixRows').replace('4000000','16000000')
    for t in ('A','B'):
        M=[pay(row) for row in a[t]]
        assert len(M)==6 and all(len(x)==6 for x in M)
        out+=f'def {t} : Mat := '+literal(M)+'\n'
    out+='def plays : List Play := [\n'
    assert len(a['equilibria'])==75
    out+=',\n'.join('  ('+literal(weights(z,'x','rows'))+', '+literal(weights(z,'y','columns'))+')' for z in a['equilibria'])+'\n]\n\n'
    part=original[original.index('def transpose '):original.index('theorem a1 :')]
    out+=part.replace('z.1.length == 5','z.1.length == 6').replace('plays.length = 39','plays.length = 75')
    names=['equilibriumChecks','distinctChecks']
    for tag,label in [('a','A'),('b','BT')]:
        for k in range(1,6):
            name=tag+str(k);names.append(name)
            out+=f'theorem {name} : nonzero {label} {k} {comb(6,k)*comb(6,k+1)} := by decide\n'
    return out+'\n'+''.join('#print axioms '+name+'\n' for name in names)+'end SixRows\n'
if __name__=='__main__':
    (HERE/'Six75.lean').write_text(source(),encoding='utf8',newline='\n')
    print('Six75.lean built from the rational strategy table, 75 pairs and 1572 difference minors.')
