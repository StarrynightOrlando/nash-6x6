"""Exact comparison of two independent signed incidence enumerations.
The reduced row and label profiles are for candidate matching only.
A complete entrywise equality after two permutations is required for a match.
"""
from pathlib import Path
from collections import defaultdict
import sys

def read(base,q,p):
    n=12-2*q
    rows=(base/f'm15d12q{q}p{p}.txt').read_bytes().splitlines()
    for line in rows:
        f=line.split()
        assert len(f)==19 and f[:4]==[b'u',str(n).encode(),b'p',str(p).encode()]
        C=[tuple(map(int,x.split(b',')))for x in f[4:]]
        assert all((0<=a<1<<n and 0<=b<=a and a&b==b and not b&((1<<p)-1))for a,b in C)
        A=tuple(tuple(2 if (b>>i)&1 else (a>>i)&1 for a,b in C)for i in range(n))
        assert all((r.count(1),r.count(2))==((4,0)if i<p else (3,2))for i,r in enumerate(A))
        yield A

def profile(A,p,e=1):
    R=range(len(A))
    signed=[(i<p,e*(1 if i<p//2 or p<=i<(p+len(A))//2 else -1))for i in R]
    c=[tuple(sorted((signed[i],v)for i,v in enumerate(col)if v))for col in zip(*A)]
    label=[(signed[i],tuple(sorted((c[j],v)for j,v in enumerate(A[i]) if v)))for i in R]
    return tuple(sorted(label)),label

def iso(A,B,p):
    xx,pr=profile(A,p)
    for e in (1,-1):
        yy,qr=profile(B,p,e)
        if xx!=yy:continue
        n=len(A)
        targets=[[j for j in range(n)if pr[i]==qr[j]]for i in range(n)]
        order=sorted(range(n),key=lambda i:len(targets[i]))
        src=[]
        code=[0]*15
        for i in order:
            code=[3*x+y for x,y in zip(code,A[i])]
            src.append(sorted(code))
        corr=[-1]*n
        def branch(k,used,tape):
            if k==n:
                # Sort the columns by their full vectors to obtain a bijection.
                perm=[-1]*15
                for j,jj in zip(sorted(range(15),key=lambda t:code[t]),
                                sorted(range(15),key=lambda t:tape[t])):
                    perm[j]=jj
                assert sorted(corr)==list(range(n)) and sorted(perm)==list(range(15))
                assert all(pr[i]==qr[corr[i]] for i in range(n))
                assert all(A[i][j]==B[corr[i]][perm[j]]for i in range(n)for j in range(15))
                return True
            i=order[k]
            for j in targets[i]:
                if used>>j&1:continue
                result=[3*x+y for x,y in zip(tape,B[j])]
                if sorted(result)!=src[k]:continue
                corr[i]=j
                if branch(k+1,used|1<<j,result):return True
            return False
        if branch(0,0,[0]*15):return True
    return False

def compare(a,b,q,p):
    seen=defaultdict(list);n=0;count=[0,0];which=[set(),set()]
    for idx,path in enumerate((a,b)):
        for A in read(path,q,p):
            count[idx]+=1
            key=min(profile(A,p,e)[0]for e in (1,-1))
            for j,B in seen[key]:
                if iso(A,B,p):break
            else:
                j=n;n+=1
                seen[key].append((j,A))
            which[idx].add(j)
    assert which[0]==which[1],(q,p,count,n,len(which[0]-which[1]),len(which[1]-which[0]))
    if n:print('q',q,'p',p,'rows',*count,'same signed classes',n,flush=True)
    return n
if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    root=Path(__file__).resolve().parents[2]
    a=Path(sys.argv[1])if len(sys.argv)>1 else root/'work/d15'
    b=Path(sys.argv[2])if len(sys.argv)>2 else a
    classes=[sum(compare(a,b,q,p)for p in range(0,13-2*q,2)) for q in range(5)]
    print('OK two-way comparison, signed classes by q:',classes,flush=True)
