"""Use integer arithmetic for the BH comparison, check records and report combined margins."""
from fractions import Fraction as Q
from pathlib import Path
from itertools import combinations_with_replacement as ordered,combinations,product

def check(p):
    if not p:raise ArithmeticError('rejected')

def read(path):
    header,*rows=Path(path).read_text().splitlines()
    n,cut=map(int,header.split())
    check(len(rows)==n and 1<=n<=16)
    return cut,[list(map(int,r.split())) for r in rows]

def norm(scores):
    return sum(abs(sum((-1)**sum(bits)*scores.get(tuple(sorted(i+j for i,j in zip(v,bits))),0) for bits in product((0,1),repeat=3))) for v in product(range(7),repeat=3))

def verify():
    cut,tri=read('triple.txt')
    c,gates=read('gate.txt')
    check(cut==c and len(tri)==len(gates) and cut==8)
    last=0
    upper=Q(0)
    count=0
    for j,(u,v) in enumerate(zip(tri,gates),1):
        check(len(u)==84+33+1 and len(v)==2+28+33+2 and u[83]==0)
        check(max(map(abs,u+v))<=200000 and u[84:-1]==v[30:-2])
        check(v[0]==last<v[1] and v[-2]>=0)
        last=v[1]
        triple=dict(zip(ordered(range(7),3),u[:84]))
        gate=dict(zip(ordered(range(7),2),v[2:30]))
        size=norm(triple)
        check(size<10**7)
        for bins in ordered(range(7),5):
            a=sum(triple[x] for x in combinations(bins,3))
            b=sum(gate[x] for x in combinations(bins,2))
            for alt in range(7):
                r=max([0]+[i for i,k in enumerate(sorted((*bins,alt)),1) if k<i])
                true=sum(k<r for k in bins)
                check(10*24000*true<=max(1,r)*(a+(b if alt>=2 else 0)))
                count+=1
        bound=Q(u[-1]+v[-1],120*24000)
        upper=max(upper,bound)
        print(j,'gate',v[0],v[1],'mixed norm',size,'upper',bound)
    check(last==120000 and upper<Q(1,20))
    print('PASS',count,'cases, max FDR',upper)

if __name__=='__main__':
    verify()

