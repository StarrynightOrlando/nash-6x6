"""Verify the hypotheses of the article, allowing all inactive 4:1 labels."""
from classify import *
def linked6(F):
    V=set().union(*F)
    for x,y in combinations(V,2):
        if {i for i,f in enumerate(F) if x in f} != {i for i,f in enumerate(F) if y in f}:continue
        L={f-{x,y} for f in F if x in f}
        if len(L)!=6:continue
        S=set().union(*L)
        A={z for z in S if sum(z in g for g in L)==3}
        if len(A)==2 and len(S)==5 and all(len(f&A)==1 for f in L):
            return sub({x,y})+' '+sub(A)+' '+sub(S-A)
def suspension(F,E):
    V=set().union(*F)
    if len(F)!=6 or len(V)!=8:return
    A={x for x in V if sum(x in f for f in F)==3}
    if len(A)!=2:return
    H={frozenset(V-A-f)for f in F}
    if len(H)!=3 or any(len(g)!=2 for g in H) or set().union(*H)!=V-A:return
    if len(set(F))!=6 or any(len(f)!=5 or len(f&A)!=1 for f in F):return
    if any(len(g&e)!=1 for g in H for f,e in zip(F,E)if g<=f):return
    return sub(A)+' '+','.join(sorted(map(sub,H)))
def seven(F,E):
    V=set().union(*F)
    if len(F)!=6 or len(set(F))!=6 or len(V)!=7 or any(len(f)!=5 for f in F):return
    for s in V:
        Q=V-{s}
        P={frozenset(Q-f)for f in F if s in f}
        X={x for f in F if s not in f for x in Q-f}
        if len(P)!=3 or any(len(g)!=2 for g in P) or set().union(*P)!=Q:continue
        if len(X)!=3 or any(len(g&X)!=1 for g in P):continue
        if any(len(g&e)!=1 for g in P for f,e in zip(F,E)if g<=f and s in f):continue
        return sub({s})+' '+','.join(sorted(map(sub,P)))+' X='+sub(X)
def check(T):
    M,R,F,E,H=decompose(T)
    if T[1]==0 and (l:=linked6(F)):return ('six',l)
    c=components(F)
    if len(c)!=2:return
    for x,y in [c,c[::-1]]:
        L=suspension([F[i]for i in x],[E[i]for i in x])
        if not L or len(y)!=6:continue
        if set().union(*(F[i]for i in x)) & set().union(*(F[i]for i in y)):continue
        if T[1]==2 and (I:=set.intersection(*(set(F[i])for i in y))):
            return ('cone',L+' apex='+sub(I))
        if T[1]==0 and (v:=seven([F[i]for i in y],[E[i]for i in y])):
            return ('seven',L+' vs '+v)
if __name__=='__main__':
    by=defaultdict(list)
    for name,T in allrows():
        v=check(T)
        if v:
            assert shape(T) is None
            by[v[0]].append(name)
            print(name,*v)
        elif shape(T) is None:by['remaining'].append(name)
    for k,vs in by.items():print(k,len(vs),' '.join(vs))
