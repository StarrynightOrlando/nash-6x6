"""Construct explicit S -> representative bijections. No imports from the search.
Usage: py -B merge40.py completed40.txt classes40_0.txt mapping.cert
No assumption that the target representatives are unique up to relabeling.
"""
from pathlib import Path
from hashlib import sha256
from collections import defaultdict, Counter
import sys,time

LABELS=tuple(range(11))
VALID=frozenset(v for v in range(2048) if v.bit_count()==5)
DIGITS="0123456789a"
PARTS={v:tuple(i for i in LABELS if v>>i&1) for v in VALID}

def checked(values,raw,number):
    if len(values)!=40 or len(set(values))!=40 or any(v not in VALID for v in values):
        raise ValueError(f"{raw}, line {number}: expected 40 distinct five-subsets")
    return tuple(sorted(values))

def parse_source(data,i):
    v=data.split()
    if not v:raise ValueError(f"source, line {i}: empty line")
    if len(v)==40:return checked(list(map(int,v)),'source',i)
    n,m=map(int,v[:2])
    if not (40<=n<=56 and 0<=m<1<<n and m.bit_count()==40 and len(v) in (n+2,n+3)):
        raise ValueError(f"source, line {i}: malformed raw selection")
    if len(v)==n+3 and (len(v[-1])!=330 or not set(v[-1])<=set(b'+-?')):
        raise ValueError(f"source, line {i}: malformed optional signs")
    F=list(map(int,v[2:2+n]))
    if len(set(F))!=n or any(f not in VALID for f in F):
        raise ValueError(f"source, line {i}: invalid facet table")
    return checked([f for j,f in enumerate(F) if m>>j&1],'source',i)

def profile(S):
    # All data here only guide lookup. Final comparison uses the full sets.
    incid=[0]*11
    for bit,f in enumerate(S):
        for i in PARTS[f]:incid[i]|=1<<bit
    degree=[a.bit_count() for a in incid]
    val=tuple((degree[i],tuple(sorted((degree[j],(a&b).bit_count()) for j,b in enumerate(incid) if i!=j)))
              for i,a in enumerate(incid))
    return incid,val,tuple(sorted(val))

def renamed(S,mapping):
    return tuple(sorted(sum(1<<mapping[i] for i in PARTS[f]) for f in S))

def bijection(S,T,sm,tm,sp,tp):
    choices=[tuple(j for j in LABELS if sp[i]==tp[j]) for i in LABELS]
    order=sorted(LABELS,key=lambda i:(len(choices[i]),-sp[i][0],i))
    mapping=[None]*11
    def visit(k,taken,groups):
        if k==11:
            return tuple(mapping) if renamed(S,mapping)==T else None
        a=order[k];l=sm[a]
        for b in choices[a]:
            if taken>>b&1:continue
            r=tm[b]
            # Partition the 40 rows by the incidence pattern on mapped vertices.
            # Both sides must have equal multiplicity for every partial pattern.
            extra=[]
            for x,y in groups:
                u,v=x&l,y&r
                if u.bit_count()!=v.bit_count():break
                if u:extra.append((u,v))
                if x!=u:extra.append((x^u,y^v))
            else:
                mapping[a]=b
                answer=visit(k+1,taken|1<<b,extra)
                if answer is not None:return answer
        return None
    return visit(0,0,[((1<<40)-1,(1<<40)-1)])

def read_lines(p):
    data=p.read_bytes()
    h=sha256(data).hexdigest()
    if data.startswith(b'\xef\xbb\xbf'):data=data[3:]
    rows=data.splitlines()
    if not rows:raise ValueError(f"empty input {p}")
    return h,rows

def build(source,classes,dest):
    if dest.resolve() in (source.resolve(),classes.resolve()):raise ValueError("certificate cannot replace input")
    start=time.perf_counter()
    ht,rows=read_lines(classes)
    targets=[];lookup=defaultdict(list)
    for i,line in enumerate(rows,1):
        T=checked(list(map(int,line.split())),'target',i)
        vertices,p,key=profile(T)
        lookup[key].append(len(targets))
        targets.append((T,vertices,p))
    print("target rows",len(targets),"profile buckets",len(lookup),"maximum bucket",max(map(len,lookup.values())),flush=True)
    hs,rows=read_lines(source)
    usage=Counter();cached={};attempts=0
    records=[f"S40-ISO-v1 {len(rows)} {len(targets)}",hs,ht]
    for i,line in enumerate(rows,1):
        S=parse_source(line,i)
        if S in cached:
            j,sig=cached[S]
        else:
            vertices,p,key=profile(S)
            for j in lookup.get(key,()):
                T,v,q=targets[j];attempts+=1
                perm=bijection(S,T,vertices,v,p,q)
                if perm is not None:
                    if set(perm)!=set(LABELS) or renamed(S,perm)!=T:raise ArithmeticError("bad bijection")
                    sig=''.join(DIGITS[z] for z in perm)
                    cached[S]=j,sig
                    break
            else:raise ValueError(f"NO REPRESENTATIVE for input {i}: {S}")
        usage[j]+=1
        records.append(f"{i} {j+1} {sig}")
        if i%10000==0:print("mapped",i,"used representatives",len(usage),flush=True)
    out=('\n'.join(records)+'\n').encode('ascii')
    dest.write_bytes(out)
    print("rows",len(rows),"distinct labeled selections",len(cached),"representatives used",len(usage),"bijections tried",attempts,
          "seconds",round(time.perf_counter()-start,3))
    print("source SHA256",hs)
    print("target SHA256",ht)
    print("certificate SHA256",sha256(out).hexdigest())

if __name__=='__main__':
    if len(sys.argv)!=4:raise SystemExit("py -B merge40.py completed40.txt classes40_0.txt mapping.cert")
    build(*map(Path,sys.argv[1:]))
