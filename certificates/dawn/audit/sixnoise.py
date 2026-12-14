"""Exact six-test cell comparisons and the coefficient in sixnoise.md."""
from fractions import Fraction as F
from itertools import product
from math import factorial
from flint import arb, ctx

ctx.prec = 192


def score(x, y, u, v, a, b):
    vals = (x,y,u,v,a,b)
    r = max(k for k in range(7) if sum(w <= k for w in vals) >= k)
    return F(sum(w <= r for w in vals[:4]), max(r,1))


def cells():
    count = joint = 0
    for x,y,a,b in product(range(1,8), repeat=4):
        if abs(x-y) > 1 or b > 4:
            continue
        i,j,d = x <= 2, y <= 2, a > 4
        s,t = x <= 4, y <= 4
        if d and (max(x,y) > 3 or (b < 4 and not (i and j))):
            continue
        baseline = F(i+j+s+t,4)
        cost = F((i != j)+(s != t),4)+F((i and j) != d,2)
        assert baseline-score(x,y,7,7,a,b) >= cost
        if b == 4 and a == (7 if d else 4):
            assert baseline-score(x,y,7,7,a,b) == cost
        count += 1
    gate = lambda x: 7 if x <= 2 else 4
    for x,y,a,b in product(range(1,7),range(1,7),range(1,8),range(1,8)):
        if (a > 4) == (x <= 2) and (b > 4) == (y <= 2):
            assert score(x,x,y,y,a,b) <= score(x,x,y,y,gate(x),gate(y))
            joint += 1
    print("single", count, "joint", joint)


def median():
    n = 32
    pi = arb.pi()
    coef = [arb(0)]*(4*n+3)
    for i in range(n+1):
        x = arb(1)/((-4)**i*factorial(i))
        coef[2*i+1] += x/(2*(2*i+1))
        for j in range(n+1):
            y = arb(1)/((-12)**j*factorial(j)*(2*j+1))
            coef[2*i+2*j+2] += x*y/((12*pi).sqrt()*(2*i+2*j+2))
    err = arb(4)/(4**(n+1)*factorial(n+1))
    def diff(t):
        z = arb(0)
        for c in reversed(coef):
            z = t*z + c
        return z - pi.sqrt()/6
    lo,hi = arb(0),arb(1)
    assert diff(lo) < -err < err < diff(hi)
    for _ in range(120):
        m = (lo+hi)/2
        if diff(m) < -err:
            lo = m
        else:
            assert diff(m) > err
            hi = m
    return lo.union(hi)


def constants():
    m = median()
    phi = lambda x: (1+(x/arb(2).sqrt()).erf())/2
    mad = (1+4*(-m*m/4).exp()*phi(m/arb(6).sqrt())
           -2*phi(m*(arb(2)/3).sqrt()))/arb.pi().sqrt()
    c = 1/arb.pi().sqrt()+mad/3
    # night/audit/constant.txt, rounded outwards
    old = arb("0.0602913480717495931626055740606712617 +/- 2e-37")
    threshold = old*old/(2*c*c)
    for name,x in [("median",m),("absolute loss",mad),("C",c),("critical coefficient",threshold)]:
        assert x.rad() < arb("1e-33")
        print(name,x)


if __name__ == "__main__":
    assert __debug__
    cells()
    constants()
    print("PASS")
