"""Replay the three small simultaneous-flip bounds with the project RUP checker."""
from pathlib import Path
import gzip
import shutil
import subprocess as sp
import sys
import tempfile

folder=Path(__file__).resolve().parent
root=folder.parents[1]
sys.path.insert(0,str(root/'code'))
from odd_sat import instance

def verify(m,generate=False):
    goal=(m-3)**2//2+2
    n,C,_=instance(m,goal,3)
    proof=folder/f'odd_{m}_{goal}_3.rup.gz'
    if generate:
        sys.path.insert(0,str(root/'tmp'/'lib'))
        from pysat.solvers import Solver
        with Solver(name='g4',bootstrap_with=C,with_proof=True) as solver:
            if solver.solve():
                raise RuntimeError(f'Unexpected satisfying assignment for m={m}')
            with gzip.open(proof,'wt',encoding='ascii',newline='\n') as out:
                for line in solver.get_proof():
                    if not line.startswith('d'):
                        print(line,file=out)
    with tempfile.TemporaryDirectory(dir=folder) as t:
        cnf=Path(t)/'check.cnf'
        rup=Path(t)/'check.rup'
        with cnf.open('w',encoding='ascii',newline='\n') as f:
            print('p cnf',n,len(C),file=f)
            for c in C:print(*c,0,file=f)
        with gzip.open(proof,'rb') as src, rup.open('wb') as dst:
            shutil.copyfileobj(src,dst)
        print('m',m,'goal',goal,'variables',n,flush=True)
        sp.run([root/'tmp'/'rup.exe',cnf,rup],check=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    for m in (7,9,11):verify(m,'--generate' in sys.argv)
