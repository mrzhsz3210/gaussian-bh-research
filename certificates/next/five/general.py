"""Independent finite regressions for the analytic argument in general.md."""
from fractions import Fraction as F
from itertools import product
from math import lcm


def check_layers(m):
    d = lcm(*range(1,m+1))
    for r in product(range(1,m+1),repeat=m):
        levels, value = [0]*(m+1), 0
        for b,k in enumerate(r,1):
            if b<=k:
                levels[k] = 1+max(levels[:k])
                value += d//k
        if value > d+(max(levels)-1)*(m-1)*d//m:
            raise ArithmeticError(r)
    return m**m


def check_example(k,m):
    total = F()
    for i in range(k-m):
        for b in range(1,k+1):
            bins = [b]+[k+1]*(k-m-1)+[m+1 if i!=j or b>1 else k+1 for j in range(m)]
            rank = max([0]+[j for j,p in enumerate(sorted(bins),1) if p<=j])
            if rank>=b:
                total += F(1,rank)
    if total != k-F(m,m+1):
        raise ArithmeticError((k,m,total))


if __name__=="__main__":
    print("PASS", sum(map(check_layers,range(2,8))), "forced rejection sequences")
    for k in range(2,33):
        for m in range(1,k//2+1):
            check_example(k,m)
    print("PASS isolated-event constructions for 2 <= K <= 32, n >= m")
