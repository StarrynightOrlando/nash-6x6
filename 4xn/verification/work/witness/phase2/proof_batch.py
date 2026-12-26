from proof_formula import *
import os
from pathlib import Path
from array import array
from itertools import chain
import ctypes, hashlib
dll=ctypes.CDLL(str(Path(os.environ.get('RUP_DLL',Path(__file__).with_name('rup_dll.dll'))).resolve()))
verify=dll.verify
verify.argtypes=[ctypes.c_int,ctypes.c_int,ctypes.c_int,ctypes.c_void_p,ctypes.c_int]
verify.restype=ctypes.c_int
def replay(clauses,proof,nv):
 a=array('i',chain.from_iterable(c+[0] for c in clauses))
 n=0
 for line in proof:
  if line.startswith('d'):continue
  assert line.split()[-1]=='0'
  a.extend(map(int,line.split()));n+=1
 if not n:a.append(0);n=1  # Empty trace allowed only if unit propagation alone proves contradiction.
 result=verify(nv,len(clauses),n,a.buffer_info()[0],len(a))
 assert result==0,(result,len(clauses),n)
 return n,hashlib.sha256(a).hexdigest()
def test(F,mode,budget=18000):
 C,h,nv=formula(F,min(2,mode))
 assert mode==1
 with Solver(name='g4',bootstrap_with=C,with_proof=True) as s:
  ans=s.solve()
  if ans is False:
   n,sha=replay(C,s.get_proof(),nv)
   return 'RUP',n,sha
  elif ans is None:return 'timeout',budget,'-'
  else:
   selected=set(s.get_model())
   return 'SAT',sum(v in selected for v in h.values()),','.join(str(f) for f,v in h.items() if v in selected)
def run(file,start=0,stride=1,budget=18000,mode=1):
 t0=time.time();count=Counter();tot=0
 for nr,l in enumerate(open(file)):
  if nr%stride!=start:continue
  src,id,*F=map(int,l.split());n=len(F);t=time.time()
  assert src==15 and n<=90 and len(F)==len(set(F))
  ans,k,detail=test(F,mode,budget)
  assert ans=='RUP', (id,ans,k,detail)
  count[ans]+=1
  if ans=='RUP':tot+=k
  print(id,n,ans,k,round(time.time()-t,4),detail,flush=True)
 print('done',dict(count),tot,round(time.time()-t0,2),flush=True)
if __name__=='__main__':run(sys.argv[1],*map(int,sys.argv[2:]))

