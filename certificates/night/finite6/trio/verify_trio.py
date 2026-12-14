"""Third-rank joint event and second-rank marginal events for a triple plus a singleton."""
from pathlib import Path
from itertools import product,combinations,combinations_with_replacement
from fractions import Fraction as Q
import sys
import numpy as np

assert __debug__
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'duoplus'))
from check import inputs,expectations,S,T,N,pairs
from lower import comparison,arb
R=128
assert N%(2*R)==0
def rows():
    seen=np.zeros((12,R),dtype=bool)
    result=[]
    for line in Path('prices.txt').read_text().splitlines():
        items=list(map(int,line.split()))
        assert len(items)==62 and max(map(abs,items))<=121*S
        a,b,c,d=items[:4]
        assert 0<=a<b<=12 and 0<=c<d<=R and min(items[-2:])>=0
        seen[a:b,c:d]=True
        result.append((items[:4],items[4:32],items[32:60],*items[-2:]))
    assert seen.all()
    return result
def discrete(P,Qp,x,y):
    A={z:t for z,t in zip(pairs,P)}
    B={z:t for z,t in zip(pairs,Qp)}
    count=0
    for u,v,p in product(combinations_with_replacement(range(7),3),range(7),pairs):
        k=max([0]+[j for j,b in enumerate(sorted(u+(v,)+p),1) if b<j])
        f=60*(sum(b<k for b in u)+(v<k))//max(1,k)
        price=3*(sum(A[t] for t in combinations(u,2))+sum(B[tuple(sorted((b,v)))] for b in u))
        n=sum(b<3 for b in u)
        a=sum(b<2 for b in p)
        b=sum(b<3 for b in p)
        price+=x*a*(9*((v==1)-(v==0))-n)+y*(9*(b==2)*((v==2)-(v==0))-b*n)
        assert price>=9*f*S
        count+=1
    return count
def run():
    pieces=rows()
    total=sum(discrete(*row[1:]) for row in pieces)
    print('PASS pieces',len(pieces),'states',total)
    lines=Path('costs.txt').read_text(encoding='utf-8-sig').strip().splitlines()
    assert lines[-66]=='PASS intervals 5159 M 8192 N 8192'
    costs=[]
    for s in lines[-65:]:
        i,a,b=map(int,s.split())
        assert i==len(costs) and 0<=a<=S and 0<=b<=S
        if costs:assert a<=costs[-1][0] and b<=costs[-1][1]
        costs.append((a,b))
    tab=inputs()
    k=np.minimum(R//2,np.maximum(np.arange(N+1)-1,0)//(N//R))
    peak=0
    for dom,P,Qp,x,y in pieces:
        H=expectations(P,tab)
        fee=np.array([-(-2*(x*i+y*j)*T//S) for i,j in costs],dtype=np.int64)
        F=expectations(Qp,tab)+fee[k]
        a,b,c,d=[v*(N//R) for v in dom]
        z=sum(int(H[l:b+1].max()) for l in (0,a//2,a))
        z+=int(F[c:d+1].max())+2*int(F[c:min(N,d+b)+1].max())
        peak=max(peak,z)
        print('box',dom,'alpha',x,'beta',y,'numerator',z)
    center=Q(peak,3*S*T*7200)
    print('center',center,'display',float(center))
    mid=Q(1,20)
    for l,r,k in [(Q(49966,10**6),mid,Q(11,5)),(mid,Q(50013,10**6),Q(8))]:
        value=comparison(l)
        upper=center+k*(r-l)
        print(l,r,'mixed upper',upper,'null lower',value.str(20))
        assert arb(upper.numerator)/upper.denominator<value
    print('PASS')
if __name__=='__main__':run()

