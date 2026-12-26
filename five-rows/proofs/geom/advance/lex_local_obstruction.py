from verify_lex6 import *
R=[10,9,8,7,1,2,3,4,5,6]
X=[47,155,182,781,817,902,920,1561,1667,1676,1712,2105,2211,2220,2976,3085,3206,3224,3457,3617]
Y=[62,143,179,775,793,908,944,1549,1585,1670,1688,1921,2093,2214,2232,2849,3097,3203,3212,3744]
U=(2**13-2)^(1<<7)
def members(t):return [j for j in range(1,13) if t>>j&1]
def obstruction(t,E):
    B=U^t;c=B
    while c:
        if all(f&c and f&(B^c)for f in E):return False
        c=(c-1)&B
    return True
def run():
    F=chirotope_facets(R)
    W={f^128 for f in F if f&128}
    A=[x<<1 for x in X];B=[x<<1 for x in Y];E=A+B
    assert len(F)==112 and len(W)==56
    assert len(A)==len(B)==20 and len(set(E))==40 and set(E)<=W
    assert all((u^v).bit_count()>=4 for z in (A,B) for u,v in choose(z,2))
    print('Q,alpha,triple',evaluate(R,True))
    print('star',len(W),'hit',len(E),'misses',len(W)-len(E))
    obs=[]
    for t0 in choose(subsets(U),3):
        t=sum(t0)
        if not obstruction(t,E):continue
        C=E[:]
        for f in E:
            if obstruction(t,set(C)-{f}):C.remove(f)
        obs.append((len(C),t,C))
    print('cuts',len(obs))
    if obs:
        h,t,C=min(obs)
        print(h,members(t),[(f>>1,members(f),members(f&~t))for f in C])
if __name__=='__main__':run()
