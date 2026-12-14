"""Seven one-sided tests with two identical three-step functions.
Prove a uniform comparison on a closed level interval. See seven.md.
This program checks the finite comparisons and the tail constants.
"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from flint import arb, acb, ctx
import sys

A, B, D = F(404, 1000), F(138, 1000), F(658, 1000)
Q0, Q1 = F(4, 10**15), F(12, 10**7)
BREAKS = [Q0, F(45, 10**8), F(1, 10**6), Q1]
PRICES = [171, 41, 5]
TRUTH = {(2, 2): 4, (2, 5): -12, (5, 2): -12, (2, 6): -10,
         (6, 2): -10, (4, 6): -30, (6, 4): -30, (6, 6): 40}
TRUTH = {k: F(v, 60) for k, v in TRUTH.items()}


def real(r):
    return arb(r.numerator)/r.denominator


def upper_tail(t):
    return (t/arb(2).sqrt()).erfc()/2


def signal(x):
    return 8 if x <= 2 else 4 if x <= 8 else 2


@lru_cache(None)
def bh(i, j, k):
    truths = [i, i, j, j, k]
    items = sorted(truths+[signal(i), signal(j)])
    r = max([0]+[s for s in range(1, 8) if items[s-1] <= s])
    return F(sum(t <= r for t in truths), max(r, 1))


def base(i, j):
    def g(v):
        return F(int(v <= 2)+int(v <= 4), 2)
    pair = sum(c for (u, v), c in TRUTH.items() if i <= u and j <= v)
    return g(i)+g(j)+pair-F(int(i == 9 and j <= 2)+int(j == 9 and i <= 2), 3)


def lose(i, j, k):
    r = 1+int(i == 9)+int(j == 9)
    return bh(i, j, 8)+F(int(k <= r), r)-bh(i, j, k)


def finite():
    prices = {(i, k): max(lose(i, j, k)/(2 if j <= 7 else 1)
                           for j in range(1, 10))
              for i, k in product(range(1, 8), repeat=2)}
    def p(i, k):
        return prices.get((i, k), F(0))
    labels = 0
    for i, j, k in product(range(1, 10), range(1, 10), range(1, 9)):
        assert base(i, j) == bh(i, j, 8)
        assert p(i, k)+p(j, k) >= lose(i, j, k)
        labels += 1
    diff = {}
    for i, k in prices:
        v = p(i, k)-p(i+1, k)-p(i, k+1)+p(i+1, k+1)
        if v:
            diff[i, k] = v
    for i, k in product(range(1, 10), range(1, 9)):
        assert sum(v for (r, s), v in diff.items() if i <= r and k <= s) == p(i, k)
    print("PASS finite cells", labels, "pair differences", len(diff))
    print("Loss table in units of 1/120")
    for i in range(1, 8):
        nums = [120*p(i, k) for k in range(1, 8)]
        assert all(x.denominator == 1 for x in nums)
        print(*(int(x) for x in nums))
    return diff


def check_global():
    z = real(F(47, 10))
    assert upper_tail(z) > real(Q1)
    cost = 6*sum(k*arb(k).log() for k in range(2, 8))/7
    cost /= arb(1).exp()*z**2
    assert cost < real(F(2, 3))
    print("PASS global-null cost coefficient below 2/3 by the project path bound")


def extra():
    a, b, d = map(real, (A, B, D))
    z = arb(8)
    assert 7*upper_tail(z) > real(Q0)
    assert (1-1/(2*z*z)).exp() > 2 and (2-2/(z*z)).exp() > 7
    assert (1-1/z**2) > arb("0.98") and (1-2/z**2) > arb("0.96")
    assert b/(1-b*b).sqrt() > arb("0.138")
    assert 0 < (a-b*b)/(1-b*b) < 1
    assert (d/z+b*(1+2/z**2))/(1-b*b).sqrt() < arb("0.23")
    assert a*arb("0.98")/(1-a*a).sqrt() > arb("0.43")
    assert ((1-a)/(1+a)).sqrt()*arb("0.96") > arb("0.62")
    assert ((1-b)/(1+b)).sqrt()*arb("0.96") > arb("0.83")
    gain = 2*arb("0.138")*(2*arb(2).log()-arb(1)/4)/(3*(1+3/z**2))
    def decay(c):
        return (-32*(arb(c)**2-arb("0.23")**2)).exp()
    loss = (4*decay("0.43")/(3*arb("0.43"))+28*decay("0.62")/arb("0.62")+
            35*decay("0.83")/arb("0.83")+98*decay(1)/3)
    assert gain > arb("0.095") and loss < arb("0.050")
    print("PASS tail gain above 0.095 and loss below 0.050, z >= 8")
    sigma = arb(1)/10**16
    assert upper_tail(arb(10)) < arb("1e-22")
    err = 39*42*sigma*arb("0.4")+20*upper_tail(arb(10))
    assert err < arb("7e-14") and upper_tail(d) > arb("0.2")
    assert arb("3.4")/(1+18*real(Q1)/7) > 3
    assert 1/(2*arb.pi()).sqrt() < arb("0.4")
    print("PASS fixed positive definite perturbation, loss below 7e-14")


def at(q, tangent, P):
    """Positive and negative parts after normalization by q."""
    a, b, d, h = map(real, (A, B, D, q/7))
    x = {i: arb(2).sqrt()*(2*i*h).erfcinv() for i in range(1, 8)}
    assert x[7] > real(F(47, 10)) and upper_tail(d) > 4*h and d > 0
    values = {}
    def integral(u, v, r, triple=False):
        def kernel(s, analytic):
            den = 1-s*s
            t = (-(u*u+v*v-2*s*u*v)/(2*den)).exp()/den.sqrt(analytic=analytic)
            if triple:
                z = (1-a).sqrt()*(d-s*v)
                y = z/(2*den*(1+a-2*s*s)).sqrt(analytic=analytic)
                t *= y.erfc()
            return t
        ans = acb.integral(kernel, 0, r)
        assert ans.is_finite() and ans.imag.contains(0)
        return ans.real/(2*arb.pi())
    def rectangle(i, j, rho):
        key = min(i, j), max(i, j), rho
        if key not in values:
            values[key] = (i*j*h*h+integral(x[i], x[j], real(rho)))/(7*h)
        return values[key]
    def corner(i, r):
        return (i*h*upper_tail(d)+integral(d, x[i], -r))/(7*h)
    def both(i):
        return (i*h*tangent+integral(d, x[i], -b, True))/(7*h)
    s1, s2 = corner(1, b), corner(2, b)
    t1, t2, t3 = map(both, (1, 2, 3))
    leak = corner(2, a)
    terms = [(1, s2), (-2, s1), (1, t1), (-1, t2), (F(1, 3), t3), (-F(2, 3), leak)]
    terms.extend((w, rectangle(i, j, A)) for (i, j), w in TRUTH.items())
    terms.extend((-2*w, rectangle(i, k, B)) for (i, k), w in P.items())
    assert all(t > 0 and t.rad() < arb("1e-16") for c, t in terms)
    pos = sum(real(c)*t for c, t in terms if c > 0)
    neg = sum(-real(c)*t for c, t in terms if c < 0)
    return pos, neg


def run(fine):
    ctx.prec = 192 if fine else 120
    assert 0 < A < 1 and 0 < B < 1 and (1+A) > 2*B*B
    P = finite()
    check_global()
    extra()
    d = real(D)
    def density(s, analytic):
        return (-(d**2)/(1+s)).exp()/(1-s*s).sqrt(analytic=analytic)
    x = acb.integral(density, 0, real(A))
    assert x.is_finite() and x.imag.contains(0)
    start = upper_tail(d)**2+x.real/(2*arb.pi())
    assert start > 0 and start < upper_tail(d)
    print("Bits", ctx.prec, "a b d", A, B, D)
    @lru_cache(None)
    def node(x):
        return at(x, start, P)
    def floor(x):
        return int((x*10**12).lower().floor().unique_fmpz())
    leaves = []
    def recurse(l, r, depth, margin):
        left, right = node(l), node(r)
        assert left[0] < right[0] and left[1] < right[1]
        val = left[0]-right[1]-real(2*r/3)
        if val > real(margin):
            leaves.append((l, r, floor(val), depth, int(margin*10**6)))
            return
        assert depth < 40, (l, r, val)
        mid = (l+r)/2
        recurse(l, mid, depth+1, margin)
        recurse(mid, r, depth+1, margin)
    print("Rounded-down gap ratios in units of 1e-12")
    for q in [Q0, F(1, 10**7), F(3, 10**7), *BREAKS[1:]]:
        x, y = node(q)
        print("Endpoint", q, floor(x-y-real(2*q/3)), flush=True)
    for lo, hi, target in zip(BREAKS[:-1], BREAKS[1:], PRICES, strict=True):
        grid = [lo, hi] if not fine else [lo+i*(hi-lo)/3 for i in range(4)]
        for l, r in zip(grid, grid[1:]):
            recurse(l, r, 0, F(target, 10**6))
    end = Q0
    for l, r, g, dep, price in leaves:
        assert end == l < r and g >= price*10**6
        print(l, r, g, dep, price)
        end = r
    assert end == Q1
    for price in PRICES:
        group = [t[2] for t in leaves if t[-1] == price]
        print("Checked goal", price, "intervals", len(group), "min", min(group))
    print("PASS symmetric seven-test separation", Q0, Q1,
          "intervals", len(leaves), "depth", max(t[3] for t in leaves),
          "minimum", min(t[2] for t in leaves))


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--fine"]):
        raise SystemExit("Use assertions and --fine or no options")
    run(bool(sys.argv[1:]))

