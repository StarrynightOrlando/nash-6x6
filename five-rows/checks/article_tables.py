"""Generate the reproducible English witness tables. Compare every primitive weight."""
from pathlib import Path
from fractions import Fraction as Q
from math import comb
from collections import Counter
import json,itertools
R=Path(__file__).resolve().parent.parent
E=R/'english'
def game(stem):
    g=json.loads((R/'certificates'/(stem+'.json')).read_bytes())
    A,B=([[Q(x) for x in r] for r in g[k]] for k in ['A','B'])
    rows,cols=len(A),len(A[0])
    sig=set()
    for obj in g['equilibria']:
        I,J=map(tuple,(obj['rows'],obj['columns']))
        assert len(I)==len(J) and tuple(sorted(set(I)))==I and tuple(sorted(set(J)))==J
        assert (I,J) not in sig;sig.add((I,J))
        x,y=[Q(z) for z in obj['x']],[Q(z) for z in obj['y']]
        assert len(x)==len(I) and len(y)==len(J) and min(x+y)>0 and sum(x)==sum(y)==1
        scores1=[sum(A[i][j]*v for j,v in zip(J,y)) for i in range(rows)]
        scores2=[sum(B[i][j]*v for i,v in zip(I,x)) for j in range(cols)]
        best=lambda z:tuple(i for i,v in enumerate(z) if v==max(z))
        assert best(scores1)==I and best(scores2)==J
    trials=sum(comb(rows,j)*comb(cols,j) for j in range(1,min(rows,cols)+1))
    diffs=sum(comb(rows,j+1)*comb(cols,j)+comb(rows,j)*comb(cols,j+1) for j in range(1,min(rows,cols)+1))
    print(stem,diffs,trials,len(sig),sorted(Counter(len(i)for i,_ in sig).items()))
    return g
def make(check=False):
    def save(name,content):
        p=E/name
        if check:assert p.read_text(encoding='ascii').strip()==content.strip(),p
        else:p.write_text(content.strip()+'\n',encoding='ascii',newline='\n')
    data=game('game39')
    rows=[]
    for j,c in enumerate(data['equilibria'],1):
        if j>1 and len(c['rows'])!=rows[-1][1]:rows.append(None)
        def expand(s,v,prob,n):
            a=[0]*n
            for i,k in zip(s,v):a[i]=k
            assert [Q(k,sum(a)) for k in v]==list(map(Q,prob))
            return a
        x=expand(c['rows'],c['x_weights'],c['x'],5)
        y=expand(c['columns'],c['y_weights'],c['y'],6)
        rows.append([j,len(c['rows']),*x,*y])
    tex='\n'.join(r'\midrule' if row is None else ' & '.join(map(str,row))+r' \\' for row in rows)
    assert tex.strip()==(R/'paper/plays.tex').read_text('ascii').strip()
    save('weights.tex',tex+'\n'+r'\bottomrule')
    mats=[]
    for n in (8,10,12):
        g=game('short'+str(n))
        assert len(g['equilibria'])==n*n+2*n-9
        mats.append(r'\paragraph{'+str(n)+' columns and '+str(len(g['equilibria']))+r' equilibria.}')
        mats.extend([r'\begingroup\small\setlength{\arraycolsep}{3.3pt}',r'\[',r'\begin{aligned}'])
        for k in ('A','B'):
            mats.append(k+r'&=\begin{pmatrix}')
            mats.append(('\\\\\n').join('&'.join(map(str,r)) for r in g[k]))
            mats.append(r'\end{pmatrix}'+(r',\\[4pt]' if k=='A' else '.'))
        mats.extend([r'\end{aligned}',r'\]',r'\endgroup'])
    save('shortmatrices.tex','\n'.join(mats))
    g=game('swap6x6')
    F=[set(x)for x in g['selected']]
    pairs={p:sum(set(p)<=x for x in F)for p in itertools.combinations(range(12),2)}
    assert Counter(pairs.values())=={12:12,16:18,17:6,18:12,20:12,25:6}
    assert all(38<=sum(pairs[x]for x in itertools.combinations(T,2))<=66 for T in itertools.combinations(range(12),3))
    print('pair profile',sorted(Counter(pairs.values()).items()))
    for n in (6,8,10,12):
        g=game('nested_'+str(n))
        assert len(g['equilibria'])==n*n+2*n-9
if __name__=='__main__':
    import sys
    if not __debug__:sys.exit('Assertions required')
    make('--check' in sys.argv)
