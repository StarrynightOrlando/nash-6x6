from extension import *
g=[
 '0125a 01359 01456','0127a 23578','01467 03469 03589','01379 01478 02369','0147a','0179a','02568 45678 5689a','1347a 3469a','14578','1458a 3589a','1237a 2369a','34578','35789']
def fg(g):return [[frozenset(int(c,16) for c in y) for y in row.split()] for row in g]
def find(x,y,known):
    for t in masks(U,7):
        a={j for j in t if known.get(t-{j},0)*signs(t,j)>0}
        b={j for j in t if known.get(t-{j},0)*signs(t,j)<0}
        if (t-a)<=x and (t-b)<=y or (t-a)<=y and (t-b)<=x:return t
    raise ValueError()
if __name__=='__main__':
    if not __debug__:raise SystemExit('Run with assertions enabled')
    K,P=solve_data();known=initial(K)
    groups=fg(g)
    assert len(groups)==13 and set.union(set(),*groups)==P-K
    for row in groups:
        print(*map(show,row),'|',*[show(find(x,y,known)) for x,y in choose(row,2)])
