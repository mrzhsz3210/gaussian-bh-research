"""Exhaust all integer partitions, with exact rational scores exp(sum of W)."""
from fractions import Fraction
from functools import lru_cache
from itertools import combinations


@lru_cache(None)
def factor(a,b):
    c=a+b
    return Fraction(c**(c*c),a**(a*c)*b**(b*c))


def generate(n,k):
    if n==0:
        yield ()
        return
    for j in range(1,min(n,k)+1):
        for t in generate(n-j,j):
            yield (j,)+t


def audit(n):
    table=[]
    for p in generate(n,n):
        value=Fraction(1)
        for a,b in combinations(p,2):
            value*=factor(a,b)
        table.append((value,p))
    table.sort(reverse=True)
    best=[p for v,p in table if v==table[0][0]]
    if n<=15:
        assert best==[(1,)*n]
    else:
        assert (1,)*n not in best
    print(n,len(table),best)


if __name__=='__main__':
    assert __debug__
    for n in range(2,23):
        audit(n)
