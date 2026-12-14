"""Analytic derivative bounds for a fixed equicorrelated six-null BH family."""
from math import comb
from fractions import Fraction as F

from flint import arb, arb_series, ctx

assert __debug__


def scalar(x):
    return arb(x.numerator) / x.denominator


def pivot(edges, rank, ratio, m):
    # The pivot crosses rank k iff the other five cumulative counts equal
    # k-1 at k and stay below j at j<k, and below j-1 at j>k.
    assert all(x < y for x, y in zip(edges, edges[1:]))
    t = arb_series([0, 1])
    prev = arb_series([0])
    weight = {0: arb_series([1])}
    for j in range(1, 8):
        upper = (1+((edges[j-1]-t)/arb(2).sqrt()).erf())/2 if j <= 6 else arb_series([1])
        mass = upper-prev
        prev = upper
        if j < rank:
            counts = range(j)
        elif j == rank:
            counts = [rank-1]
        elif j <= 6:
            counts = range(rank-1, j-1)
        else:
            counts = [5]
        powers = [arb_series([1])]
        for _ in range(max(counts)-min(weight)):
            powers.append(powers[-1]*mass)
        weight = {k: sum(comb(5-i, k-i)*p*powers[k-i] for i,p in weight.items() if i<=k)
                  for k in counts}
    poly = weight[5]
    assert poly.prec >= 2*m+1
    partial = poly[0]
    factor = arb(1)
    for k in range(1, m+1):
        factor *= ratio*(2*k-1)
        partial += factor*poly[2*k]
    delta = -5*ratio
    assert 0 <= delta < 1
    error = delta**(m+1)/(1-delta**2).sqrt()
    return partial+arb(0,error.upper())


def slopes(left, right, corr=F(-68207,500000), m=50):
    assert 0 < left < right < 1 and 0 >= corr > F(-1,5)
    ctx.prec = 192
    ctx.cap = 2*m+1
    r = scalar(corr)
    cond = r/(1+r)
    ratio = cond/(1-cond)
    def thresholds(q):
        z = [(scalar(q)*j/3-1).erfinv()*arb(2).sqrt() for j in range(1,7)]
        return [[(v-r*u)/(1-r).sqrt() for v in z] for u in z]
    low, high = thresholds(left), thresholds(right)
    assert all(x<y for a,b in zip(low,high) for x,y in zip(a,b))
    def total(a,b):
        return sum(k*pivot(row[:k-1]+[other[k-1]]+row[k:],k,ratio,m)
                   for k,(row,other) in enumerate(zip(a,b),1))
    return total(high, low), total(low, high)


if __name__ == '__main__':
    check = slopes(F(1,20),F(50001,10**6),F(0))
    assert check[0] < 1 < check[1]
    for i in range(-8,8):
        a,b = F(2000+i,40000), F(2001+i,40000)
        lo,hi = slopes(a,b)
        assert lo > scalar(F(10065,10000)) and hi < scalar(F(100667,100000))
        print(a,b,lo.str(10),hi.str(10))
    print("PASS 1.0065 < G'(q) < 1.00667 on [0.0498,0.0502]")
