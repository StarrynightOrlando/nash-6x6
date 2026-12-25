"""Certificate discovery. Floating point proposes weights only. Use check.py to validate."""
from finalpoly import *
import json,math
from fractions import Fraction
from scipy.sparse import vstack
def certificate(s):
 G=gen(5)[2]
 L=[];C=[]
 for g in G:
  a=[s[abs(i)]*(1 if i>0 else -1) for i in g];p=[a[i]*a[i+1] for i in (0,2,4)]
  if not all(p):continue
  if abs(sum(p))==3:return 'conflict'
  i=2*p.index(-sum(p))
  for j in (0,2,4):
   if j!=i:C.append([abs(g[t]) for t in (i,i+1,j,j+1)]);L.append([list(g),i//2,j//2])
 m=len(C)
 Z=coo_matrix((np.tile([1,1,-1,-1],m),(np.arange(m).repeat(4),np.array(C).ravel())),(m,len(s))).tocsr()
 # Remove comparisons involving a variable that cannot cancel.
 active=np.arange(m)
 while True:
  Y=Z[active]
  bad=(np.abs(Y.sum(axis=0).A1)==abs(Y).sum(axis=0).A1)
  keep=(abs(Y[:,bad]).sum(axis=1).A1==0)
  if all(keep):break
  active=active[keep]
 if not len(active):return None
 Q=vstack([Z[active].T,np.ones((1,len(active)))])
 r=linprog(np.random.default_rng(87).uniform(.5,1.5,len(active)),A_eq=Q,b_eq=np.r_[np.zeros(len(s)),1],method='highs-ipm')
 if not r.success:return None

 support=[int(i) for i,v in zip(active,r.x) if v>1e-12]
 rows={}
 for j,idx in enumerate(support):
  for k,a in zip(C[idx],[1,1,-1,-1]):
   row=rows.setdefault(k,{})
   row[j]=row.get(j,Fraction(0))+a
 piv={}
 for row in sorted(rows.values(),key=len):
  while row:
   j=min(row);lead=row[j]
   if j not in piv:
    piv[j]={k:x/lead for k,x in row.items()};break
   for k,x in piv[j].items():
    row[k]=row.get(k,0)-x*lead
    if not row[k]:del row[k]
 assert len(piv)+1==len(support),(len(piv),len(support))
 vals=[Fraction(1)]*len(support)
 for j in sorted(piv,reverse=True):vals[j]=-sum((x*vals[k] for k,x in piv[j].items() if k!=j),Fraction(0))
 lcm=math.lcm(*(x.denominator for x in vals))
 co={i:int(x*lcm) for i,x in zip(support,vals) if x}
 assert co and min(co.values())>0
 check=[0]*len(s)
 for i,u in co.items():
  for j,sg in zip(C[i],[1,1,-1,-1]):check[j]+=u*sg
 assert not any(check)
 return [L[i]+[u] for i,u in co.items()]
def make(job):
 i,F=job
 try:s=force(F)
 except AssertionError:return i,'conflict'
 cert=certificate(s)
 print(i,'undecided' if not cert else len(cert),flush=True)
 return i,cert
if __name__=='__main__':
 from concurrent.futures import ProcessPoolExecutor
 u={}
 for i,(_,F,S,T) in enumerate(candidates()):u.setdefault(tuple(F),i)
 with ProcessPoolExecutor(6) as ex:
  obj=dict(ex.map(make,[(i,f) for f,i in u.items()]))
 Path('data/proof.json').write_text(json.dumps(obj,sort_keys=True))

