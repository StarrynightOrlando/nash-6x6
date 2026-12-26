"""Independent normalized defect enumeration, m=13, 0<=q<=3, u=10-2q.
Uses separately ordered row types and ternary columns; no C++ imports.
A timeout is an exception and does not count as an exclusion.
"""
from itertools import product,combinations
from time import process_time
import sys
ALL=(1<<10)-1
def entries(t):
    while t:
        a=t&-t
        yield a
        t-=a
setbits=[tuple(entries(t)) for t in range(1024)]
supportpairs=[tuple(combinations([x.bit_length()-1 for x in h],2)) for h in setbits]
def validate(d,p,n):
    # Rows 0..p-1 have four active positions each. Symbols on other rows:
    # 1 = degree-three mark (minority), 2 = degree-four mark (majority).
    assert len(d)==13 and all(len(c)==n for c in d)
    sign=lambda i:(1 if i<p//2 or p<=i<(n+p)//2 else -1)
    for i,r in enumerate(zip(*d)):
        assert (r.count(1),r.count(2))==((4,0) if i<p else (2,3))
    assert all(sum(sign(j) for j in range(n) if t[j]==1)==0 for t in d)
    assert all(sum(sign(i)*((x==y==1) if i<p else (x!=y)-(x==y==2)) for i,(x,y) in enumerate(zip(a,b)) if x*y)==0 for a,b in combinations(d,2))

def search(p,holes,limit=30):
    n=10-2*holes
    ALL=(1<<n)-1
    tic=process_time()
    q=(1<<p)-1
    pos=(1<<(p//2))-1|(((1<<((n-p)//2))-1)<<p)
    neg=ALL^pos
    val=[(x&pos).bit_count()-(x&neg).bit_count() for x in range(1024)]
    # Unlike the production routine, order by increasing active weight
    # then compare rows with minority below majority.
    vectors=[]
    for digits in product(*([(0,1)]*p+[(0,1,2)]*(n-p))):
        k=n-digits.count(0)
        if k==1:continue
        if holes==0 and (k<3 or k>5*n-p-36):continue
        if k==2 and digits.count(1)!=2:continue
        one=sum(1<<j for j,x in enumerate(digits) if x==1)
        if val[one]:continue
        two=sum(1<<j for j,x in enumerate(digits) if x==2)
        active=one|two
        # Same-type neighboring rows are kept in reverse lexicographic order.
        bad=sum(1<<j for j in range(n-1) if digits[j]<digits[j+1])
        eq=sum(1<<j for j in range(n-1) if digits[j]==digits[j+1])
        vectors.append((k,digits,one,two,active,bad,eq))
    vectors.sort(key=lambda col:(col[0],tuple(-d for d in col[1])))
    joinmask=sum(1<<j for j in range(n-1) if j+1 not in (p//2,p,(n+p)//2))
    results=[];nodes=0
    # Row counts are maintained as separate capacities. Active supports
    # on row pairs and triples forbid coincident ridges at their creation.
    r1=[4]*p+[2]*(n-p)
    r2=[0]*p+[3]*(n-p)
    use=[0]*10;minor=[0]*10
    path=[]
    def visit(pool,total,ordering,cost):
        nonlocal nodes
        nodes+=1
        if not nodes%256 and process_time()-tic>limit:raise TimeoutError((p,nodes))
        k=13-len(path)
        if not k:
            found=[v[1] for v in path];validate(found,p,n);results.append(found);return
        required=avoid1=avoid2=0
        for j in range(n):
            if r1[j]+r2[j]>k:return
            if r1[j]+r2[j]==k:required|=1<<j
            if not r1[j]:avoid1|=1<<j
            if not r2[j]:avoid2|=1<<j
        if not pool:return
        # Previous compatibility is inherited by this whole pool.
        filtered=[v for v in pool if not(v[2]&avoid1 or v[3]&avoid2 or required&~v[4])]
        if not filtered:return
        for ix,col in enumerate(filtered):
            w,ds,a,b,f,desc,eq=col
            if k*w>total:break
            if desc&ordering:continue
            add=int(w<3 or (w==3 and any(prev[4]==f for prev in path)))
            if add>cost:continue
            low=min(k-1,cost-add)
            if total<(1+low)*w+(k-1-low)*max(3,w):continue
            bad=False
            for i,j in supportpairs[f]:
                common=use[i]&use[j]
                nr=common.bit_count()
                if nr>=4:
                    bad=True;break
                if nr==3:
                    # At both endpoints of the ridge determine the signs
                    # of the unshared directions from the four known signs.
                    def direction(v):
                        high=(v<p or (minor[v]&common).bit_count()+(ds[v]==1)==1)
                        # If high, the omitted direction is the minority.
                        return (1 if pos>>v&1 else -1)*(-1 if high else 1)
                    if direction(i)==direction(j):bad=True;break
                    if any(use[h]&common==common for h in range(n) if h not in (i,j) and f>>h&1):
                        bad=True;break
            if bad:continue
            nxt=[]
            if k>1:
                bound=total-(k-1)*w
                left=right=0
                for j in range(ix,len(filtered)):
                    z=filtered[j]
                    if z[0]>bound:break
                    if not holes and w==3 and z[4]==f:continue
                    aa,bb=z[2],z[3]
                    if val[(q&a&aa)|(a&bb)|(b&aa)]!=val[b&bb]:continue
                    nxt.append(z);left|=aa;right|=bb
                if not nxt:continue
                if any((r1[t]>(ds[t]==1) and not left>>t&1) or (r2[t]>(ds[t]==2) and not right>>t&1) for t in range(n)):continue
            bit=1<<len(path);path.append(col)
            for h in setbits[f]:
                i=h.bit_length()-1
                use[i]|=bit
                if a&h:r1[i]-=1;minor[i]|=bit
                else:r2[i]-=1
            visit(nxt,total-w,ordering&eq,cost-add)
            for h in setbits[f]:
                i=h.bit_length()-1
                use[i]^=bit
                if a&h:r1[i]+=1;minor[i]^=bit
                else:r2[i]+=1
            path.pop()
    visit(vectors,5*n-p,joinmask,4*holes)
    print('q',holes,'p',p,'columns',len(vectors),'states',nodes,'results',len(results),'cpu',round(process_time()-tic,3),flush=True)
    return results


if __name__=='__main__':
    if not __debug__:raise SystemExit('Run with assertions enabled')
    from pathlib import Path
    for q in ([int(t) for t in sys.argv[1:]] or (3,2,1,0)):
        records=[]
        for p in range(10-2*q,-1,-2):
            rows=search(p,q)
            for y in rows:records.append(' '.join([str(q),str(p)]+[''.join(map(str,c)) for c in y]))
        Path(__file__).with_name(f'alt-defect{q}.txt').write_text('\n'.join(records)+'\n')

