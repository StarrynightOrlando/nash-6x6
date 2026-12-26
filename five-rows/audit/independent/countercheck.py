"""Independent integer-only determinant audit of a rational bimatrix game.

Run: py -B countercheck.py [file.game.json ...]
Ignores all polytope metadata to solve.  No imports from the search program.
"""
import json, sys, pathlib
from math import lcm, gcd
from fractions import Fraction
from itertools import combinations as choose, permutations
from collections import Counter
from functools import lru_cache
from hashlib import sha256

@lru_cache(None)
def terms(n):
    return [(p,(-1)**sum(p[i]>p[j] for i,j in choose(range(n),2)))
            for p in permutations(range(n))]

def det(a):
    s=0
    for p,t in terms(len(a)):
        for i,j in enumerate(p):t*=a[i][j]
        s+=t
    return s

def clear(a):
    value=[[Fraction(x) for x in row] for row in a]
    k=lcm(*(x.denominator for row in value for x in row))
    return [[x.numerator*(k//x.denominator) for x in row] for row in value]

def differences(M,I,J):
    return [[M[i][j]-M[I[0]][j] for j in J] for i in I[1:]]

def generic(M):
    m,n=len(M),len(M[0])
    counts=[]
    for k in range(1,min(n,m-1)+1):
        checked=0
        for I in choose(range(m),k+1):
            for J in choose(range(n),k):
                d=det(differences(M,I,J))
                assert d!=0,("genericity not proved",I,J)
                checked+=1
        counts.append(checked)
    return counts

def witness(M,I,J):
    D=differences(M,I,J)
    z=[(-1)**j*det([r[:j]+r[j+1:] for r in D]) for j in range(len(J))]
    assert all(z)
    if z[0]<0:z=[-a for a in z]
    if min(z)<0:return None
    h=gcd(*z)
    z=[a//h for a in z]
    pay=[sum(row[j]*p for j,p in zip(J,z)) for row in M]
    assert all(pay[i]==pay[I[0]] for i in I)
    if any(v>=pay[I[0]] for i,v in enumerate(pay) if i not in I):return None
    return tuple(Fraction(t,sum(z)) for t in z)

def solve(A,B):
    m,n=len(A),len(A[0])
    C=list(zip(*B))
    gA,gB=generic(A),generic(C)
    print("genericity nonzero minors A, B^T",gA,gB,"total",sum(gA)+sum(gB))
    found={};tested=[];counts=[];sides=[]
    for k in range(1,min(m,n)+1):
        n1=n2=nt=ns=0
        for I in choose(range(m),k):
            for J in choose(range(n),k):
                nt+=1
                y=witness(A,I,J)
                x=witness(C,J,I)
                n1+=int(y is not None)
                n2+=int(x is not None)
                if x and y:
                    found[I,J]=x,y
                    ns+=1
        counts.append(ns);tested.append(nt);sides.append((n1,n2))
    print("support pairs",tested,"total",sum(tested))
    print("each side feasible responses y, x",sides)
    print("actual Nash equilibria",counts,"total",len(found))
    return found

def check(path):
    body=path.read_bytes()
    print(path.name,"sha256",sha256(body).hexdigest())
    src=json.loads(body);A,B=map(clear,(src["A"],src["B"]))
    m,n=len(A),len(A[0])
    assert m==len(B) and all(len(row)==n for row in A+B)
    found=solve(A,B)
    # Only now read any proposed equilibria or counts.
    supplied={}
    for rec in src.get("equilibria",[]):
        I,J=tuple(rec["rows"]),tuple(rec["columns"])
        x,y=tuple(map(Fraction,rec["x"])),tuple(map(Fraction,rec["y"]))
        assert sum(x)==sum(y)==1 and min(x+y)>0
        assert (I,J) not in supplied
        supplied[I,J]=x,y
    if "equilibria" in src:
        assert supplied==found,(len(supplied),len(found))
        print("all supplied strategies match exactly")
    if "N" in src:assert src["N"]==len(found)+1
    if "selected" in src:
        R=src["row_labels"];C=src["column_labels"]
        selected={tuple(sorted(R))}
        for I,J in found:
            selected.add(tuple(sorted([r for i,r in enumerate(R) if i not in I]+[C[j] for j in J])))
        assert selected=={tuple(z) for z in src["selected"]}
        print("labeled equilibrium supports including artificial pair match exactly")
    return found

if __name__=="__main__":
    if not __debug__:raise SystemExit("Run with assertions enabled")
    for item in (sys.argv[1:] or [pathlib.Path(__file__).resolve().parents[2]/"search/real/near6_record.game.json"]):
        check(pathlib.Path(item))
