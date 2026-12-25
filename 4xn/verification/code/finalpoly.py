from signs import *
from pysat.solvers import Solver
from scipy.optimize import linprog
import numpy as np
from scipy.sparse import coo_matrix
def force(F):
 s=np.zeros(463,dtype=int)
 s[1]=0
 L=list(polar(F));s[abs(L[0][0])]=1
 G=gen(5)[2]
 while True:
  n=np.count_nonzero(s)
  def val(i):return s[abs(i)]*(1 if i>0 else -1)
  def setv(i,v):
   assert val(i) in [0,v];s[abs(i)]=v*(1 if i>0 else -1)
  for x,y in L:
   if val(-x):setv(y,val(-x))
  for g in G:
   a=[val(i) for i in g];p=[a[i]*a[i+1] for i in (0,2,4)]
   if p.count(0)==1 and abs(sum(p))==2:
    i=2*p.index(0)
    if a[i]:setv(g[i+1],-a[i]*sum(p)//2)
    elif a[i+1]:setv(g[i],-a[i+1]*sum(p)//2)
  if np.count_nonzero(s)==n:break
 return s
def logtest(s):
 G=gen(5)[2]
 C=[]
 for g in G:
  a=[s[abs(i)]*(1 if i>0 else -1) for i in g];p=[a[i]*a[i+1] for i in (0,2,4)]
  if not all(p):continue
  assert abs(sum(p))==1
  i=2*p.index(-sum(p))
  for j in (0,2,4):
   if j!=i:C.append([abs(g[t]) for t in (i,i+1,j,j+1)])
 m=len(C)
 Z=coo_matrix((np.tile([1,1,-1,-1],m),(np.arange(m).repeat(4),np.array(C).ravel())),(m,len(s))).tocsr()
 r=linprog(np.zeros(len(s)),A_ub=Z,b_ub=-np.ones(m),bounds=(None,None))
 return r.status
if __name__=='__main__':
 R=list(candidates())
 for h in map(int,sys.argv[1:]):
  F=R[h][1]
  s=force(F)
  print(h,np.count_nonzero(s),logtest(s),flush=True)
