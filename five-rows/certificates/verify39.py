"""Independent small integer 5-by-6 counterexample. Python >= 3.9, no packages.

Run  py -3 verify39.py          for an exact verification, or
     py -3 verify39.py --write  to regenerate the list of all equilibria.
An input file is not required for the proof.
"""
from itertools import combinations as choose
from fractions import Fraction
from math import gcd, prod
import json
from pathlib import Path
import sys

A = [
    [0, 1, 3, 6, 5, 8],
    [8, 0, 0, 8, 0, 0],
    [6, 8, 1, 7, 4, 1],
    [3, 3, 7, 0, 8, 4],
    [4, 2, 4, 5, 7, 5],
]
B = [
    [0, 8, 6, 5, 1, 10],
    [2, 0, 3, 9, 8, 7],
    [7, 8, 6, 1, 2, 0],
    [0, 4, 9, 8, 5, 1],
    [10, 7, 0, 6, 8, 9],
]

def det(M):
    if not M:
        return 1
    return sum((-1)**j * x * det([row[:j] + row[j+1:] for row in M[1:]])
               for j, x in enumerate(M[0]))

def diff(M, R, S):
    # Rows of M are alternative replies, columns are pure actions of the mixer.
    return [[M[i][j] - M[R[0]][j] for j in S] for i in R[1:]]

def generic(M):
    # A tie between k+1 replies on any support of size k would give a kernel.
    result = []
    for k in range(1, min(len(M)-1, len(M[0]))+1):
        determinants = [det(diff(M, R, S))
                        for R in choose(range(len(M)), k+1)
                        for S in choose(range(len(M[0])), k)]
        assert all(determinants)
        result.append((len(determinants), min(map(abs, determinants)),
                       max(map(abs, determinants)), prod(determinants) % 1000003))
    return result

def reply(M, R, S):
    # Tying exactly the actions R by positive weights on S, with all others worse.
    D = diff(M, R, S)
    z = [(-1)**j * det([row[:j]+row[j+1:] for row in D])
         for j in range(len(S))]
    assert all(z)
    if z[0] < 0:
        z = [-u for u in z]
    if min(z) <= 0:
        return None
    d = gcd(*z)
    z = [u//d for u in z]
    pay = [sum(row[j]*u for j,u in zip(S,z)) for row in M]
    assert all(pay[i] == pay[R[0]] for i in R)
    if any(v >= pay[R[0]] for i,v in enumerate(pay) if i not in R):
        return None
    return z

def enumerate_game(A,B):
    assert len(A)==len(B) and len({len(r) for r in A+B})==1
    assert all(isinstance(z,int) for r in A+B for z in r)
    BT = list(zip(*B))
    for label, M in [('A',A),('B^T',BT)]:
        print(label, 'minors (number, min_abs, max_abs, product mod 1000003)', generic(M))
    eq = []
    counts = []
    for k in range(1,min(len(A),len(BT))+1):
        tried = nx = ny = ne = 0
        for I in choose(range(len(A)),k):
            for J in choose(range(len(BT)),k):
                tried += 1
                x = reply(BT,J,I)
                y = reply(A,I,J)
                nx += int(x is not None)
                ny += int(y is not None)
                if x is None or y is None:
                    continue
                ne += 1
                row = dict(rows=list(I),columns=list(J),x_weights=x,y_weights=y,
                           x=[str(Fraction(v,sum(x))) for v in x],
                           y=[str(Fraction(v,sum(y))) for v in y])
                eq.append(row)
        counts.append(ne)
        print('size',k,'tested',tried,'x feasible',nx,'y feasible',ny,'both',ne)
    print('real Nash equilibria',len(eq),'distribution',counts)
    return dict(A=A,B=B,indexing='zero-based row and column supports, omitted probabilities zero',
                equilibria=eq)

if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O')
    answer=enumerate_game(A,B)
    assert len(answer['equilibria'])==39
    p=Path(__file__).with_name('game39.json')
    if '--write' in sys.argv:
        with p.open('w',encoding='utf-8',newline='\n') as f:
            json.dump(answer,f,indent=2)
            f.write('\n')
    if p.exists():
        assert json.loads(p.read_text(encoding='utf-8'))==answer
        print('Exact file comparison passed.')
