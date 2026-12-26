"""Independent finite endpoint for the one-flip theorem.
Every omitted set is covered by branching on one violation at a time."""
from compact7_flip import shape,choose,Counter
from collections import defaultdict

def bits(w):
    while w:
        b=w&-w
        yield b.bit_length()-1
        w-=b

def obstruction(selected):
    U=(1<<11)-1
    # Bit unions of all facets avoiding a subset are unnecessary here.
    F=[sum(1<<j for j in f) for f in selected]
    cover={j for j in range(1,U) if all(j&f for f in F)}
    for t in range(1,U):
        if t.bit_count()==3 and not any(not (t&p) and U^t^p in cover for p in cover):
            return True
    return False

def verify(F):
    F=sorted(F,key=lambda f:tuple(sorted(f)))
    adj=[sum(1<<j for j,y in enumerate(F) if len(x&y)==4) for x in F]
    groups=defaultdict(int)
    for i,x in enumerate(F):
        for j in set(range(11))-x:groups[x|{j}]|=1<<i
    demands=[z for z in groups.values() if z.bit_count()>2]
    assert all(sum((u>>i)&1 for u in demands)<=2 for i in range(len(F)))
    def conflict(A):
        color={};P={}
        for i in bits(A):
            if i in color:continue
            color[i]=0;P[i]=[i];stack=[i]
            while stack:
                x=stack.pop()
                for y in bits(adj[x]&A):
                    if y not in color:
                        P[y]=P[x]+[y];color[y]=1-color[x];stack.append(y)
                    elif color[y]==color[x]:
                        X,Y=P[x],P[y]
                        while len(X)>1 and len(Y)>1 and X[1]==Y[1]:X,Y=X[1:],Y[1:]
                        w=X[1:]+Y[::-1]
                        assert len(w)%2 and len(set(w))==len(w)
                        return sum(1<<u for u in w)
        return 0
    solutions=set()
    def visit(A,H):
        # A is still available, H must be retained.
        budget=A.bit_count()-42
        if budget<0:return
        weight=0;branch=0;covered=0;shared=0
        for g in demands:
            w=g&A;excess=w.bit_count()-2
            if excess<=0:continue
            w&=~H
            if w.bit_count()<excess:return
            weight+=excess
            shared|=w&covered;covered|=w
            if not branch or w.bit_count()<branch.bit_count():branch=w
        if weight>2*budget or weight>budget+shared.bit_count():return
        if not branch:
            odd=conflict(A)
            if odd:branch=odd&~H
            elif not budget:
                assert obstruction([F[i] for i in bits(A)])
                solutions.add(A);return
            else:branch=A&~H
        if not budget or not branch:return
        for i in bits(branch):
            b=1<<i;visit(A^b,H);H|=b
    visit((1<<len(F))-1,0)
    return len(solutions)

def main():
    F=shape(6);assert len(F)==56
    G=Counter(f|{x} for f in F for x in set(range(11))-f)
    U=sorted([u for u,k in G.items() if k>=3],key=lambda t:sorted(t))
    assert len(U)==25 and all(G[u]==3 for u in U)
    totals=[]
    for t in U:
        H=F^{t-{x} for x in t}
        s=verify(H);totals.append(s)
        if s:print('intermediate case',''.join(format(i,'x') for i in sorted(t)),s)
    print('tested',len(U),'patches; 42-vertex bipartite subsets',sum(totals),'all fail a Radon partition')
if __name__=='__main__':
    if not __debug__:raise SystemExit('Run with assertions enabled')
    main()

