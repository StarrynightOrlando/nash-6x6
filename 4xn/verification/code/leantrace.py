"""Translate the small rank-five certificate and propose propagation steps for the Lean checker."""
from check import *
def mask(xs):return sum(1<<i for i in xs)
def answer(F,cert):
 # Encode bracket [sorted core, a,b] by signed index in check.py and
 # output only the two masks specifying a valid Pluecker relation.
 d={}
 def v(x):return sgn(x)*d.get(abs(x),0)
 def put(x,t):d[abs(x)]=sgn(x)*t
 R=[[sign((*[i for i in V if f>>i&1],j)) for j in V if not (f>>j&1)] for f in F]
 put(R[0][0],1)
 for _ in F:
  for row in R:
   a=next((v(z) for z in row if v(z)),0)
   if a:
    for z in row:
     if v(z)==-a:return ['X']
     put(z,a)
 acts=[]
 while True:
  old=len(d)
  for g in G:
   unk=[i for i,t in enumerate(g) if not v(t)]
   if len(unk)>1:continue
   s=sum(v(g[i])*v(g[i+1]) for i in (0,2,4))
   if abs(s)==3:
    return acts+['Z '+G[g]]
   if unk and abs(s)==2:
    i=unk[0]
    put(g[i],-sgn(s)*v(g[i^1]))
    acts.append('D '+G[g])
  if len(d)==old:break
 assert type(cert)==list and cert
 for row,a,b,w in cert:acts.append(f'P {G[tuple(row)]} {a} {b} {w}')
 return acts+['E']
G={g:f'{mask(c)} {mask(q)}' for g,(c,q) in zip(gp(),((c,q) for c in combinations(V,3) for q in combinations(sorted(set(V)-set(c)),4)))}
def main():
 proof=json.loads(Path('data/proof.json').read_text())
 rows=[tuple(map(int,l.split()[3:-1])) for p in sorted(Path('data/screen17').glob('*.res')) for l in p.open()]
 with open('lean/trace.txt','w') as out:
  for h,F in enumerate(rows):
   if str(h) not in proof:continue
   print('F',*F,file=out)
   for a in answer(F,proof[str(h)]):print(a,file=out)
if __name__=='__main__':main()
