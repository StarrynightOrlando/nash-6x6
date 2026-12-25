"""Independent support enumeration of the packaged rational games.
This file has no imports from the construction or the label-count scripts.
The exact comparison uses the nondegeneracy proved separately in the paper.
"""
import json,math
from pathlib import Path
from itertools import combinations
from fractions import Fraction as Q
def det(a):
 if not a:return 1
 if len(a)==1:return a[0][0]
 if len(a)==2:return a[0][0]*a[1][1]-a[1][0]*a[0][1]
 return sum(((-1)**j)*v*det([r[:j]+r[j+1:] for r in a[1:]]) for j,v in enumerate(a[0]) if v)
def mixture(pay,supp,opp):
 # Probability on supp that makes exactly opp best replies in pay.
 # Rows contain the optimality comparisons. The final row normalizes.
 A=[]
 for x in opp[1:]:
  a=[pay[x][j]-pay[opp[0]][j] for j in supp]
  d=math.lcm(*(m.denominator for m in a))
  A.append([int(v*d) for v in a])
 c=[(-1)**j*det([r[:j]+r[j+1:] for r in A]) for j in range(len(supp))]
 if not (min(c)>0 or max(c)<0):return None
 w=[Q(x,sum(c)) for x in c]
 best=sum(v*pay[opp[0]][j] for j,v in zip(supp,w))
 for y,u in enumerate(pay):
  if y not in opp and sum(u[j]*v for j,v in zip(supp,w))>=best:return None
 return tuple(w[supp.index(j)] if j in supp else Q(0) for j in range(len(pay[0])))
def verify(n):
 d=json.loads(Path(f'data/game{n}.json').read_text())
 A=[[Q(x) for x in u] for u in d['A']]
 B=[[Q(x) for x in u] for u in zip(*d['B'])]
 cases=0;found=set();hist=[]
 for k in range(1,min(4,n)+1):
  start=len(found)
  for I in combinations(range(4),k):
   for J in combinations(range(n),k):
    cases+=1
    y=mixture(A,J,I);x=mixture(B,I,J)
    if x is not None and y is not None:found.add((x,y))
  hist.append(len(found)-start)
 expected={(tuple(map(Q,x)),tuple(map(Q,y))) for x,y in d['NE']}
 assert len(expected)==len(d['NE']) and expected==found,(n,expected^found)
 print(n,cases,len(found),hist)
if __name__=='__main__':
 if not __debug__:raise RuntimeError('Do not run with -O')
 print('n support_pairs distinct_NE counts_by_support_size')
 for n in range(2,10):verify(n)
