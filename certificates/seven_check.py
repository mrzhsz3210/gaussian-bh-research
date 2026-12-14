"""Second check of the symmetric seven-test proof.

Compare the actual false discovery proportions with a supplied price
matrix, infer the other coefficients by finite differencing, and replay
the interval logs using conditional normal moments. No correlation
integrals and no imports of the primary implementation.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from pathlib import Path
import sys

from flint import arb, ctx

ROOT = Path(__file__).resolve().parent
N = 208
PRICE = ((150, 50, 30, 30, 10, 10, 0),)*2 + ((108, 48, -2, -2, -2, 0, 0),)*2 + (
    (58, -2, -2, -2, -2, 0, 0), (70, 10, 10, 10, 10, 10, 0), (75, 15, 15, 15, 0, 0, 0))


def price(i, k):
    return F(PRICE[i-1][k-1], 120) if i <= 7 and k <= 7 else F(0)


def f(i, j, k, a, b):
    # Scan a grid with h = 1. The switch tag is 9 and the suppressed
    # signal tag is 10. Only ranks 1 through 7 can be selected.
    for r in range(7, 0, -1):
        n = 2*int(i <= r)+2*int(j <= r)+int(k <= r)
        if n+(a <= r)+(b <= r) >= r:
            assert n+(a <= r)+(b <= r) == r
            return F(n, r)
    return F(0)


def fixed(i):
    return [None, 10, 10, 4, 4, 4, 4, 4, 4, 2][i]


def joint_effect(i, j):
    return (f(i, j, 8, fixed(i), fixed(j))-f(i, 8, 8, fixed(i), 4)
            -f(8, j, 8, 4, fixed(j)))


def coefficients(fn):
    d = {}
    for i, j in product(range(1, 8), repeat=2):
        r = fn(i, j)-fn(i+1, j)-fn(i, j+1)+fn(i+1, j+1)
        if r:
            d[i, j] = r
    return d


def cells():
    assert len(PRICE) == 7 and all(len(row) == 7 for row in PRICE)
    uv, loss = coefficients(joint_effect), coefficients(price)
    weighted = 0
    for i, j, k in product(range(1, 10), range(1, 10), range(1, 9)):
        p = sum(c for (r, s), c in uv.items() if i <= r and j <= s)
        extra = F(0)
        if i == 9 and j <= 2 or j == 9 and i <= 2:
            extra = -F(1, 3)
        assert p+extra == joint_effect(i, j)
        gross = f(i, j, 8, fixed(i), fixed(j))
        single = f(9 if i == 9 else 8, 9 if j == 9 else 8, k,
                   2 if i == 9 else 4, 2 if j == 9 else 4)
        actual = f(i, j, k, fixed(i), fixed(j))
        assert actual >= gross+single-price(i, k)-price(j, k)
        for a, b in product(([1, 2] if i == 9 else [fixed(i)]),
                            ([1, 2] if j == 9 else [fixed(j)])):
            assert f(i, j, k, a, b) == actual
            weighted += 1
    assert sum(f(i, 8, 8, fixed(i), 4) for i in range(1, 8)) == 3
    assert weighted == 800
    print("PASS 648 cells, including", weighted, "checks allowing either early signal at rank one")
    # Derive the weights for the three counts of early signals.
    masks = [[], [], []]
    for k in range(1, 5):
        z = [F(int(k <= i+1), i+1) for i in range(3)]
        for dest, value in zip(masks, (z[0], 2*(z[1]-z[0]), z[2]-2*z[1]+z[0])):
            dest.append(value)
    diff = [[(j+1, v-w) for j, (v, w) in enumerate(zip(row, row[1:])) if v != w]
            for row in masks]
    assert diff[0] == [(1, 1)]
    return uv, loss, diff[1], diff[2]


def real(v):
    return arb(v.numerator)/v.denominator


def phi(x):
    return (-x*x/2).exp()/(2*arb.pi()).sqrt()


def Q(x):
    return (x/arb(2).sqrt()).erfc()/2


def moments(l, u, v):
    # Integrate (u+v*y)^j against the standard density from l to 14.
    r = arb(14)
    assert -8 < l < r
    pl, pr = phi(l), phi(r)
    current = [Q(l)-Q(r)]
    left, right = u+v*l, u+v*r
    for j in range(1, N):
        value = u*current[-1]+v*(pl-pr)
        if j > 1:
            value += v*v*(j-1)*current[-2]
        current.append(value)
        pl, pr = pl*left, pr*right
    return current


def roundoff():
    m = 1+6*phi(arb(0))*arb(18).exp()
    assert m < 2*10**8
    assert 1+12*phi(arb(0))*arb(18).exp()*m < 10**18
    assert Q(arb(14)) < arb("1e-42")
    return arb(0, (2*arb(10)**18/2**N+arb("1e-42")).abs_upper())


def both_coeff(a, b):
    # Upper quadrant probability at equal thresholds. Integrate
    # -2 phi(v) Q(k v) term by term, with the exact intercept.
    r = (a-b*b)/(1-b*b)
    assert 0 < r < 1
    k = ((1-r)/(1+r)).sqrt()
    unit = phi(arb(0))
    exp_coeff = [unit]
    for j in range(1, N):
        exp_coeff.append(arb(0) if j % 2 else -exp_coeff[-2]/j)
    tail = [arb(1)/2]
    for j in range(1, N):
        tail.append(-exp_coeff[j-1]*k**j/j)
    coef = [arb(1)/4+r.asin()/(2*arb.pi())]
    for i in range(1, N):
        coef.append(-2*sum(exp_coeff[j]*tail[i-1-j] for j in range(0, i, 2))/i)
    return coef


def at(q, uv, loss, gain, overlap, poly, err):
    h = real(q)/7
    a, b, d = arb(101)/250, arb(69)/500, arb(329)/500
    x = [None]+[arb(2).sqrt()*(2*h*i).erfcinv() for i in range(1, 8)]
    assert all(4 < z < 9 for z in x[1:])

    @lru_cache(None)
    def central(i):
        return moments(x[i], arb(-8), arb(1))

    def one(i, target, rho):
        # Q((target-rho*y)/sd) centered at y = 8.
        sd = (1-rho*rho).sqrt()
        t = (target-8*rho)/sd
        slope = -rho/sd
        assert 6*abs(slope) < 3
        m = central(i)
        total = Q(t)*m[0]
        g, prev = -phi(t), arb(0)
        power = slope
        for j in range(1, N):
            total += g*power*m[j]/j
            g, prev = -(t*g+prev)/j, g
            power *= slope
        return (total+err)/(7*h)

    def two(i):
        sd = (1-b*b).sqrt()
        assert (d+14*b)/sd < 3
        nums = moments(x[i], d/sd, b/sd)
        return (sum(u*v for u, v in zip(nums, poly, strict=True))+err)/(7*h)

    terms = [(w, one(i, d, -b)) for i, w in gain]
    terms += [(w, two(i)) for i, w in overlap]
    terms += [(-F(2, 3), one(2, d, -a))]
    terms += [(c, one(i, x[j], a)) for (i, j), c in uv.items()]
    terms += [(-2*c, one(i, x[j], b)) for (i, j), c in loss.items()]
    assert all(t > 0 and t.rad() < arb("1e-12") for _, t in terms)
    return tuple(sum(real(abs(c))*t for c, t in terms if c*sign > 0) for sign in [1, -1])


def verify():
    ctx.prec = 1024
    spec = cells()
    coef = both_coeff(arb(101)/250, arb(69)/500)
    err = roundoff()
    @lru_cache(None)
    def endpoint(q):
        return at(q, *spec, coef, err)
    def floor(t):
        return int((t*10**12).lower().floor().unique_fmpz())
    intervals = 0
    for filename in ("seven-sym", "seven-sym-fine"):
        file = ROOT/"logs"/(filename+".txt")
        start = F(4, 10**15)
        count = 0
        for line in file.read_text("utf-8-sig").splitlines():
            if not line or "/" not in line.split()[0]:
                continue
            l, r, low, depth, goal = line.split()
            l, r = F(l), F(r)
            assert l == start < r
            price = 171 if l < F(45, 10**8) else 41 if l < F(1, 10**6) else 5
            assert int(goal) == price
            for cut in [F(45, 10**8), F(1, 10**6)]:
                assert not l < cut < r
            value = endpoint(l)[0]-endpoint(r)[1]-real(2*r/3)
            assert value > real(F(price, 10**6))
            assert floor(value) == int(low), (l, r, value, floor(value), low)
            count += 1
            start = r
        assert start == F(12, 10**7)
        print("PASS", filename, count, "conditional-moment comparisons")
        intervals += count
    assert intervals == 550
    print("PASS 550 level intervals and", endpoint.cache_info().currsize, "distinct nodes via conditional moments")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    verify()

