from pathlib import Path
from collections import Counter
def report(k=17):
 d=Path(f'data/screen{k}')
 c=Counter()
 for p in d.glob('*.log'):
  for l in p.open():
   j,*a=l.split()
   for i,q in enumerate(a):c[int(j[2:]),i]+=int(q)
 print('degree patches after_degree after_packing regular bipartite')
 for j in range(4,11):print(j,*[c[j,i] for i in range(5)])
 t=[sum(c[j,i] for j in range(4,11)) for i in range(5)]
 print('total',*t)
 y=list(map(sum,zip(*(map(int,p.read_text().split()[1::2]) for p in d.glob('*.stat')))))
 print('input sets orientations surviving_records',*y)
 if k==17:
  assert t==[265311289,191866694,3206302,3206302,58076]
  assert y==[58076,2387625,2411881,461]
if __name__=='__main__':report()
