"""Audit subset counters by a direct mathematical construction, independent of CardEnc internals."""
from functools import lru_cache
def counter(signals,goal,start):
 n=len(signals);k=n-goal
 assert 0<=k<n
 if k==0:return [[v] for v in signals],start
 if k==n-1:return [list(signals)],start
 table={}
 def row(i,j):
  if (i,j) not in table:table[i,j]=start+1+len(table)
  return table[i,j]
 clauses=[]
 for i in range(goal):
  clauses.append([signals[i],row(i,0)])
  for j in range(k):
   prior=row(i,j)
   if i+1<goal:clauses.append([-prior,row(i+1,j)])
   nxt=[row(i,j+1)] if j+1<k else []
   clauses.append([signals[i+j+1],-prior]+nxt)
 return clauses,start+len(table)
if __name__=='__main__':
 from packed_formula import *
 for n in range(74,91):
  top=1000
  signals=[900-i for i in range(n)]
  a=counter(signals,74,top)
  c=CardEnc.atmost([-x for x in signals],n-74,top_id=top)
  print(n,len(a[0]),a[1],c.nv,len(c.clauses),a==(c.clauses,c.nv))
  if a[0]!=c.clauses:print(a[0][:10],c.clauses[:10])
