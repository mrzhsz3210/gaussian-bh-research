"""Exact K=5 residuals and one-dimensional interval check for four true nulls."""
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, permutations, product
from flint import arb
from k5 import S, up, require


def oracle(b):
    return max([F(0)] + [F(j, j+m) for m in (0, 1) for j, v in enumerate(b, 1)
                         if v <= j+m])


def residuals():
    terms = {}
    sums = []
    for k in range(1, 5):
        total = F(0)
        for b in combinations_with_replacement(range(1, 7), k):
            lower = sum(terms[w] for j in range(1, k) for w in combinations(b, j))
            terms[b] = max(F(0), oracle(b)-lower)
            if 6 in b:
                require(terms[b] == 0, ("tail", b))
            total += terms[b]*len(set(permutations(b)))
        sums.append(total)
    require(sums == [F(3,2), 1, F(9,2), 32], sums)
    print("PASS positive residual masses", sums)


def isolated():
    for b in product(range(1, 7), repeat=3):
        bad = min(b)<=3 or b.count(4)>=2 or max(b)<=5
        for v in (1,2):
            t = sorted([v,*b])
            s = max(j for j in range(1,5) if t[j-1]<=j+1)
            require((s != 1) == bad, (v,b))
    print("PASS 432 isolation checks")


def angle():
    h = arb(11)/500
    z = [(2*j*h-1).erfinv()*arb(2).sqrt() for j in (1,2,5)]
    require(z[-1] < -1, "density")
    a, b = [(-x*x/2).exp() / ((2*arb.pi()).sqrt()*h) for x in z[:2]]
    N = 4096
    p = 800*S//1000
    slope = 410*S//1000
    intercept = 392*S//1000
    low = 2*N*S
    for j in range(1,N+1):
        g = S if j == N else up(((2*a-b)*(arb(j)/(8*(N-j))).sqrt()).erf())
        low = min(low, N*max(0,p-g)+2*slope*(j-1))
    require(low >= 2*N*intercept, low)
    h = F(11,500)
    require(1-9*h-3*h*h-4*h**3 >= F(p,S), "isolation probability")
    end = 6+6*h+18*h*h+32*h**3-F(4*intercept-slope,S)
    require(end < F(24943,5000), end)
    print("PASS", N, "closed cells, intercept >=", F(low,2*N*S))
    print("PASS q <= 11/100, four pairwise nonpositive true nulls, FDR/h <=", end)


if __name__ == "__main__":
    residuals()
    isolated()
    angle()

