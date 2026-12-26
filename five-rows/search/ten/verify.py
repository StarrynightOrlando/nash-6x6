"""Check q=0, m=15, D=12 signed records against explicit classification witnesses.
Run py -B verify.py [--inputs DIR] [--certs DIR]. No files are changed.
This verifies the given input list and its assignment to the hypotheses of
five obstructions. Reproduce the generator and the geometric exclusions separately.
"""
import argparse,hashlib,json
from collections import Counter
from itertools import combinations,permutations
from pathlib import Path

V=frozenset(range(15))
I=range(12)
amounts={0:(967,39),2:(66,12),4:(0,0),6:(48,2),8:(0,0),10:(0,0),12:(0,0)}
def directions(p):
 return [1]*(p//2)+[-1]*(p//2)+[1]*((12-p)//2)+[-1]*((12-p)//2)
def parse(line,p):
 f=line.split()
 assert f[:4]==['u','12','p',str(p)] and len(f)==19
 v=[tuple(map(int,s.split(','))) for s in f[4:]]
 assert all(0<=x<4096 and 0<=y<4096 and not y&~x and not y&((1<<p)-1) for x,y in v)
 R=tuple(tuple(-1 if y>>i&1 else 1 if x>>i&1 else 0 for x,y in v) for i in I)
 assert [Counter(row)[1] for row in R]==[4]*p+[3]*(12-p)
 assert [Counter(row)[-1] for row in R]==[0]*p+[2]*(12-p)
 return R

def source(path,hashval,p,n):
 data=path.read_bytes() if n or path.exists() else b''
 lf=data.replace(b'\r\n',b'\n')
 assert hashval in [hashlib.sha256(a).hexdigest() for a in (lf,lf.replace(b'\n',b'\r\n'))]
 vals=[parse(s,p) for s in data.decode('ascii').splitlines()]
 assert len(vals)==n
 return vals

def signature(p,R):
 # Any isomorphism forces equality of these nested multisets.
 C=list(zip(*R))
 def directed(e):
  signs=[e*v for v in directions(p)]
  labels=[tuple(sorted((i<p,signs[i],col[i]) for i in I)) for col in C]
  return tuple(sorted((i<p,signs[i],tuple(sorted((labels[j],R[i][j]) for j in V))) for i in I))
 return min(directed(-1),directed(1))

def mapcheck(p,A,B,proof):
 assert len(proof)==len(A)
 used=Counter()
 signs=directions(p)
 for i,(k,j,e,rows,cols) in enumerate(proof,1):
  assert k==i and 1<=j<=len(B) and e in (-1,1)
  assert sorted(rows)==list(I) and sorted(cols)==sorted(V)
  assert all((r<p)==(rows[r]<p) and signs[rows[r]]==e*signs[r] for r in I)
  assert all(A[i-1][r][c]==B[j-1][rows[r]][cols[c]] for r in I for c in V)
  used[j]+=1
 assert set(used)==set(range(1,len(B)+1))
 assert len({signature(p,R) for R in B})==len(B)
 return used

def verify_case(R,p,w):
 typ,*d=w
 F=[frozenset(j for j in V if R[i][j]) for i in I]
 col=[{i for i in I if R[i][j]}for j in range(15)]
 assert all(len(c)>=3 for c in col)
 O=set()
 for i,f in enumerate(F):
  if i<p:
   for x in f:O^={f-{x}}
  else:
   for x,y in combinations(f,2):
    if R[i][x]!=R[i][y]:O^={f-{x,y}}
 def universal(x,y):
  return x!=y and (col[x]<=col[y] or col[y]<=col[x])
 if typ=='even vertex':
  x,=d
  assert x in V and all(x not in f for f in O)
 elif typ=='equal odd incidences':
  x,y=d
  assert {x,y}<=V and universal(x,y)
  for i,j in combinations(V-{x,y},2):
   assert (frozenset([x,i,j]) in O)==(frozenset([y,i,j]) in O)
 elif typ=='two universal edges':
  x,a,b=d
  assert a!=b and {x,a,b}<=V and universal(x,a) and universal(x,b)
  assert not any({a,b}<=f for f in O)
 elif typ=='cut balls':
  s,t,c,a,ap,b,bp=d
  W=set(d)
  A={a,ap}
  B={b,bp}
  assert len(W)==7 and W<=V and universal(a,ap) and universal(b,bp)
  assert all(f in F[p:] for f in (A|B|{s},A|B|{t},A|{s,t,c},B|{s,t,c}))
  assert any((A|{c,bp})<=f for f in F) and any((B|{c,ap})<=f for f in F)
  assert frozenset([ap,c,b]) in O and frozenset([bp,c,a]) in O
  assert all(not f&(A|B) or f<=W for f in O)
 elif typ=='two suspensions':
  assert p==0
  e,X,Y=d
  assert e in X[0]+Y[0]
  covered=[]
  labels=[]
  for tips,pairs in (X,Y):
   assert len(tips)==2 and len(pairs)==3 and all(len(P)==2 for P in pairs)
   W=set(tips).union(*pairs)
   assert len(W)==8 and W<=V
   labels.append(W)
   for s in tips:
    for P,Q in combinations(pairs,2):
     idx=F.index({s,*P,*Q})
     covered.append(idx)
     assert all(R[idx][a]*R[idx][b]==-1 for a,b in (P,Q))
  assert labels[0]&labels[1]=={e} and sorted(covered)==list(I)
 else:
  raise AssertionError(typ)
 return typ

def main(inp,out):
 cases=json.loads((out/'cases.json').read_bytes())
 witnesses={(p,j):w for p,j,w in cases}
 assert len(cases)==len(witnesses)==53
 docs=json.loads((out/'bijections.json').read_bytes())
 assert sorted(d['p']for d in docs)==sorted(amounts)
 raw_counts=Counter()
 rep_counts=Counter()
 for d in docs:
  p=d['p']
  n,r=amounts[p]
  assert (n,r)==(d['rows'],d['classes'])
  z=inp/f'm15d12q0p{p}'
  A=source(z.with_suffix('.txt'),d['raw_sha256'],p,n)
  B=source(z.with_suffix('.reps'),d['reps_sha256'],p,r)
  used=mapcheck(p,A,B,d['maps'])
  for j,R in enumerate(B,1):
   typ=verify_case(R,p,witnesses.pop((p,j)))
   rep_counts[typ]+=1
   raw_counts[typ]+=used[j]
  print('p',p,'records',n,'representatives',r)
 assert not witnesses and sum(rep_counts.values())==53 and sum(raw_counts.values())==1081
 for case in sorted(rep_counts):print(case,rep_counts[case],raw_counts[case])
 print('OK signed bijections, distinct representatives, and obstruction hypotheses')
if __name__=='__main__':
 if not __debug__:raise SystemExit('enable assertions')
 folder=Path(__file__).resolve().parent
 a=argparse.ArgumentParser(description=__doc__)
 a.add_argument('--inputs',type=Path,default=folder.parents[1]/'work/d15')
 a.add_argument('--certs',type=Path,default=folder)
 args=a.parse_args()
 main(args.inputs,args.certs)

