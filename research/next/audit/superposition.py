"""Integrate the complete multiblock construction over all bin occupancies."""
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import comb, factorial, prod
from collections import Counter


def integral(r,n,m):
    K=r*(n+m)
    mass=[F(0) for _ in range(r+1)]
    for b in combinations_with_replacement(range(1,K+2),r):
        count=Counter(b)
        mult=factorial(r)//prod(factorial(c) for c in count.values())
        s=r-count[K+1]
        true=[v for v in b for _ in range(n)]
        fake=[n+r*j if v>n+r*(j-1) else K+1
              for v in b for j in range(1,m+1)]
        z=sorted(true+fake)
        R=max([0]+[j for j,v in enumerate(z,1) if v<=j])
        fdp=F(sum(v<=R for v in true),max(R,1))
        assert 0<=fdp<=1
        mass[s]+=mult*fdp/F(K**s)
    coefficient=F(n,n+m)*(1+sum(F(r,n+r*j) for j in range(1,m+1)))
    assert mass[0]==0 and mass[1]==coefficient
    assert all(0<=x<=comb(r,s) for s,x in enumerate(mass))
    print((r,n,m),K,*(str(x) for x in mass))


if __name__=='__main__':
    assert __debug__
    for r in (1,2,3,4):
        for n,m in ((1,1),(2,1),(3,2),(4,3)):
            integral(r,n,m)
