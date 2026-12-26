from exchange import *
def local_transfer(ck,q):
 a,b,c,d=q
 ai,bi,ci,di=[1<<i for i in q]
 U=ai|bi|ci|di
 C=ai|bi;D=ci|di
 td=set();tc=set()
 for f in ck.S:
  x=f&~U
  if f&U==di and x|bi in ck.Gpos:
   bases=[x|(1<<i) for i in bits((ck.full^U^x)|ai)]
   if all(ck.K[y][b]==ck.K[y][d] for y in bases):
    td.add(x|bi)
  if f&U==U^bi and (x|(U^di)) in ck.Kfac:
   bases=[x|ai]+[(x^(1<<i))|ai|ci for i in bits(x)]
   if all(ck.G[y][b]==-ck.G[y][d] for y in bases):
    tc.add(x|(U^di))
 assert td<=ck.k[D]-ck.S and tc<=ck.g[C]-ck.S
 raw=ck.N-len(ck.k[D]&ck.S)-len(ck.g[C]&ck.S)
 return raw,len(td),len(tc),raw-len(td)-len(tc)
def partial_orders(ck):
 for b,d in choose(ck.V,2):
  avoid=(1<<b)|(1<<d)
  pa=pc=ck.full^avoid
  for f,z in ck.K.items():
   if not f&avoid and z[b]!=z[d]:pc&=f
  for f,z in ck.G.items():
   if not f&avoid and z[b]==z[d]:pa&=~f
  for a in bits(pa):
   for c in bits(pc&~(1<<a)):
    q=a,b,c,d
    if all(t[0] and t[1] and t[3] for t in ck.ratios(q)):
     yield q
     yield a,d,c,b
