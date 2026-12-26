"""Check the supplied payoff files against the reconstructed compact7 formula."""
from compact7_direct import matrix_game, I, HERE, R
from countercheck import check
import ast,json
BASE=HERE.parents[1]/'certificates'
def scaled(rows):
    return [[1+(x-min(r))/(max(r)-min(r)) for x in r] for r in rows]
def verify(n):
    path=BASE/f'strong_{n}.json'
    W=json.loads(path.read_text())
    A,B,K,G,J=matrix_game(n)
    P=scaled(list(zip(*A)))
    assert list(map(list,zip(*P)))==[list(map(R,r)) for r in W['A']]
    assert scaled(B)==[list(map(R,r)) for r in W['B']]
    assert tuple(W['row_labels'])==I and tuple(W['column_labels'])==J
    print('normalized matrices are identical',n,flush=True)
    F=check(path)
    assert len(F)==n*n+2*n-9
def main():
    src=ast.parse((BASE/'strong.py').read_text(encoding='utf-8-sig'))
    fixed={k.targets[0].id:ast.literal_eval(k.value) for k in src.body if isinstance(k,ast.Assign) and isinstance(k.targets[0],ast.Name) and k.targets[0].id in ('K','G','I','BASE')}
    dat=json.loads((BASE/'compact7.json').read_text(encoding='utf-8-sig'))
    assert fixed['I']==I and fixed['BASE']==512
    for s in ('K','G'):assert list(map(list,fixed[s]))==dat[s]
    for n in (6,8,10,12):verify(n)
if __name__=='__main__':
    if not __debug__:raise SystemExit('Run with assertions enabled')
    main()
