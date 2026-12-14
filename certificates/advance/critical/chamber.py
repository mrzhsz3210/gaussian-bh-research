"""Exact maximization for a fixed number of isolated truth contributions."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import lcm
from pathlib import Path
import sys

root = Path(__file__).resolve().parents[2]
sys.path.extend([str(root / ".deps"), str(root / "next/seven")])
from two import grid, ball
from one import cdf, require
from flint import arb


def setup(n, v, r=2, copies=1):
    K, states, updates = grid(n, r, v)
    ranks = range(1, K+1)
    knots = sorted({F(i,j) for i in ranks for j in ranks if i <= j})
    vertices = {(F(1),)}
    ratios = set(knots) | {1/i for i in knots} | {F(0)}
    for _ in range(n-1):
        vertices = {tuple(sorted((*x,i*t), reverse=True))
                    for x in vertices for i in x for t in ratios if i*t <= 1}

    @lru_cache(None)
    def pay(ind, k, mu):
        def val(ind, state):
            for j in reversed(ranks):
                m = sum(t <= j for t in ind)
                if m + sum(p <= j for p in state) >= j:
                    return 60*m//j
            return 0
        if copies in ("mixed", "triple"):
            return [k*mu.denominator * val(ind,p) -
                    mu.denominator * sum(val((i,)*k,p) for i in ind[:k]) -
                    k*mu.numerator * sum(val((i,),p) for i in ind[k:]) for p in states]
        return [mu.denominator * val(ind,p) -
                mu.numerator * sum(val((i,)*copies,p) for i in (ind[:k] if copies == 1 else ind)) for p in states]

    def score(x, k, mu):
        den = lcm(*(t.denominator for t in x))
        a = [int(t*den) for t in x]
        cuts = sorted((t*i,j) for i in ranks for j,t in enumerate(a))
        obj = [0] * len(states)
        ind = [1] * n
        left = 0
        for right,j in cuts:
            if right > left:
                obj = [y + (right-left)*p for y,p in zip(obj,pay(tuple(ind),k,mu))]
                for l,h in updates:
                    if obj[h] > obj[l]:
                        obj[l] = obj[h]
            ind[j] += 1
            left = right
        if copies in ("mixed", "triple"):
            return (F(obj[-1],60*k*mu.denominator*den) - F(2*k+1,6)*sum(x[:k])
                    - F(11,6)*(1-mu)*sum(x[k:]))
        if copies == 2:
            return F(obj[-1],60*mu.denominator*den) - F(5,6)*sum(x)
        single = F(5,3) if v else F(11,6)
        return F(obj[-1],60*mu.denominator*den) - single*(sum(x)-mu*sum(x[:k]))

    def verify(k, mu, coeff):
        points = {tuple(x[i] for i in chosen) + tuple(x[i] for i in range(n) if i not in chosen)
                  for x in vertices for chosen in combinations(range(n),k)}
        for x in points:
            rhs = 0
            for i,j in combinations(range(n),2):
                c = coeff[(i < k) + (j < k)]
                lo,hi = sorted([x[i],x[j]])
                rhs += sum(z * min(lo,t*hi) for t,z in c.items())
            require(score(x,k,mu) <= rhs, (x,k,mu,rhs))
        print("PASS", n, "truths, v =", v, "k =", k, "mu =", mu, "vertices =", len(points))
    return verify


def g(c, d):
    # All non-final coefficients nonpositive implies maxima at interval endpoints.
    require(all(t == 1 or z <= 0 for t,z in c.items()), c)
    if d == 0:
        return sum(ball(t*z) for t,z in c.items())
    x = ball(d)
    def B(t):
        s = ball(t)
        a = s.log()/x
        return 2*(cdf(a-x/2) + s*cdf(-a-x/2) - s*cdf(-x/2))
    return sum(ball(z) * B(t) for t,z in c.items())



