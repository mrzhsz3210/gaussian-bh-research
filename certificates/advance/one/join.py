"""Exact finite dual inequalities and combination of the two analytic bounds."""
from itertools import combinations,combinations_with_replacement
from fractions import Fraction as Q
from pathlib import Path
folder=Path(__file__).parent
def rows(name):
    head,*data=(folder/name).read_text(encoding='utf-8-sig').splitlines()
    assert len(data)==int(head)
    return [list(map(int,line.split())) for line in data]
S=60000
prices=rows('prices.txt')
gates=rows('gates.txt')
assert __debug__ and len(prices)==len(gates)
maxval=last=count=0
for p,w in zip(prices,gates):
    assert len(p)==58 and len(w)==11
    C=dict(zip(combinations_with_replacement(range(1,7),3),p[:56]))
    L,g=p[-2:]
    lo,hi,*rest=w
    scores=rest[:6]
    M,R,V=rest[-3:]
    assert last==lo<hi and M==L==0 and R>=0
    last=hi
    for truth in combinations_with_replacement(range(1,7),4):
        for a in range(1,7):
            r=max([0]+[j for j,x in enumerate(sorted((*truth,a)),1) if x<=j])
            actual=Q(sum(x<=r for x in truth),max(1,r))
            u=sum(C[f] for f in combinations(truth,3))
            if a>2:u+=sum(scores[x-1] for x in truth)
            assert u>=4*S*actual,(p,w,truth,a,r,u,4*S*actual)
            count+=1
    val=Q(4*(g+V)+R,4*S*100)
    assert val<Q(1,20)
    print(lo,hi,val)
    maxval=max(val,maxval)
assert last==10**6
print('PASS',count,'cases. Combined upper bound',maxval)
