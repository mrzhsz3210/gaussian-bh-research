"""Independent interval-to-interval check of the five-test middle argument.

This script reads the raw integer prices and endpoint goals. It does not
call the supplied interpolation or bivariate integration code. It assumes
the separate pointwise and angular inequalities against those goals.
See interpolation.md for the panel bounds and the integer recurrence.
"""
from functools import lru_cache
from fractions import Fraction as F
from itertools import combinations_with_replacement
import json
from pathlib import Path
import sys

from flint import arb, arb_series, ctx
import numpy as np

BASE = Path(__file__).resolve().parent / "night/mid/cert"
D = 10**7
UNIT = 10**6
SCALE = 10**18
PARTS = 12
DEGREE = 16
PANELS = 6


def ball(t):
    return arb(t.numerator) / t.denominator


def upper(x):
    assert x.is_finite()
    return int(x.upper().ceil().unique_fmpz())


def floor(x):
    assert x.is_finite()
    return int(x.lower().floor().unique_fmpz())


@lru_cache(None)
def quantile(q):
    assert 0 < q < 1
    if 2*q == 1:
        return arb(0)
    return arb(2).sqrt()*ball(2*q-1).erfinv()


def all_null(q, rho):
    # Rank-one endpoint is exact. The other CDFs are integrated along
    # the negative-correlation axis, on dyadic shells near correlation -1.
    if rho == -1:
        c = lambda a, b: max(a+b-1, F(0))
        return ball(q+c(q, q)-c(2*q/5, q)-c(3*q/5, q))
    assert -1 < rho <= 0
    x, y, z = map(quantile, (q, 2*q/5, 3*q/5))
    # q^2 - (2/5)q^2 - (3/5)q^2 = 0 at independence.
    # Put s=-rho and differentiate the whole combination at once.
    def density(center, order):
        s = arb_series([center, 1], prec=order+1)
        minus, plus = 1-s, 1+s
        common = 1/((minus*plus).sqrt() * (2*arb.pi()))
        def ratio(t):
            return (-((x+t)*(x+t))/(4*minus)-((x-t)*(x-t))/(4*plus)).exp()
        val = common*(ratio(y)+ratio(z)-(-(x*x)/minus).exp())
        assert val.prec >= order+1
        return val
    level = ball(q)
    left = F(0)
    while left < -rho:
        right = min(-rho, (1+left)/2)
        radius = (right-left)/(2*PANELS)
        b = ball(radius)
        for j in range(PANELS):
            m = ball(left+(2*j+1)*radius)
            u = density(m, DEGREE-1)
            broad = m+arb(0, b.abs_upper())
            assert broad > -1 and broad < 1
            remainder = density(broad, DEGREE)[DEGREE].abs_upper()
            error = 2*remainder*b**(DEGREE+1)/(DEGREE+1)
            level += sum(2*u[k]*b**(k+1)/(k+1) for k in range(0, DEGREE, 2))
            level += arb(0, error.abs_upper())
        left = right
    assert level.is_finite() and level.rad() < arb(1)/10**9
    return level


def lower_endpoints(l, r, rho):
    left, right = F(l, UNIT), F(r, UNIT)
    err = arb(0)
    if rho == -1:
        assert 2*left >= 1
    else:
        mag = quantile(left).union(quantile(right)).abs_lower()
        k = ball(rho)
        err = ((1-k)/(1+k)).sqrt()*(k*mag*mag/(1+k)).exp()*ball((right-left)**2/4)
    return [all_null(q, rho)-err for q in (left, right)]


def green(ceilings):
    """Largest Green integral of the nonnegative integer step majorant.

    The time step is 1/n. A ceiling is in units of 1/SCALE. The stored
    value, slope have scales 2*n**3*SCALE and 2*n**2*SCALE respectively.
    """
    n = len(ceilings)
    assert n > 0 and all(type(y) is int and y >= 0 for y in ceilings)
    slope = sum((2*n-2*j-1)*b for j, b in enumerate(ceilings))
    val = cap = 0
    for b in ceilings:
        if b > 0 and 0 < slope < 2*n*b:
            cap = max(cap, val+(slope*slope+4*n*b-1)//(4*n*b))
        val += slope-n*b
        slope -= 2*n*b
        cap = max(cap, val)
    assert val == 0 and slope <= 0
    denom = 2*n**3*SCALE
    return F(cap, denom)


@lru_cache(None)
def path(c):
    l, r = c
    endpoints = [quantile(F(l*(PARTS-j)+r*j, PARTS*D)) for j in range(PARTS+1)]
    rows = []
    for a, b in zip(endpoints, endpoints[1:]):
        h = a.union(b)
        lo, hi = h.abs_lower(), h.abs_upper()
        # Take the extrema of the normal density from zero and the two ends.
        lower, higher = lo*lo, hi*hi
        v = ball(F(r-l, D))*(2*arb.pi()).sqrt()*(lower.union(higher)/2).exp()
        rows.append((h, lower, v))
    return tuple(rows)


@lru_cache(None)
def bound(a, b, k):
    assert 1 <= k <= 32
    A, B = a[0]+b[0]-D, a[1]+b[1]-D
    if A == B == 0 or (a[0] == a[1] and b[0] == b[1]):
        return 0
    p = arb.pi()
    root = (2*p).sqrt()
    e = arb(1).exp()
    limit = None if k == 32 else (p*k/64).tan()
    weights = []
    largest = arb(0)
    for j, ((x, xx, v), (y, yy, w)) in enumerate(zip(path(a), path(b), strict=True)):
        h = (v+w).abs_upper()
        top = h*h*(-(xx+yy)/4).exp()
        if limit is not None:
            dist = (x-y).abs_lower()
            top *= (-dist*dist/(8*limit*limit)).exp()
        largest = largest.max(top.upper())
        l = (PARTS-j)*A + j*B
        r = (PARTS-j-1)*A + (j+1)*B
        if l*r > 0:
            q = root*min(abs(l), abs(r))/(D*PARTS)
            width = q.max((x+y).abs_lower())
            cap = 2/(e.sqrt()*width)
            if limit is not None:
                cap = cap.min(limit)
        elif limit is not None:
            cap = limit
        else:
            # An uncapped crossing requires the integrated bound below.
            continue
        weights.append(upper(top*cap*SCALE/(4*p)))
    claims = []
    if len(weights) == PARTS:
        claims.append(green(weights))
    if A*B <= 0:
        assert A != B
        scale = largest*D/(p*abs(A-B))
        claims.append(F(upper(scale*SCALE/8), SCALE))
        if A*B == 0:
            claims.append(F(upper(scale*SCALE/(2*root*e*e.sqrt())), SCALE))
    value = min(claims)
    return -(-value.numerator*SCALE//value.denominator)


def charge(c, truth, helper, endpoints, common):
    # Array axes (first truth, marked coordinate, last truth).
    dims = (truth, helper, truth)
    m = len(helper)+1
    assert len(c) == 21*m and all(type(v) is int and abs(v) <= 300000 for v in c)
    a = np.zeros((6, m, 6), np.int64)
    for u, (i, j) in enumerate(combinations_with_replacement(range(6), 2)):
        a[i, :, j] = a[j, :, i] = c[u*m:(u+1)*m]
    n = 0
    for i, j, rem in ((0, 2, 1), (0, 1, 2), (1, 2, 0)):
        lo, hi = endpoints if rem == 1 else common
        diff = np.diff(np.diff(a, axis=i), axis=j)
        low = diff.min(axis=rem)
        high = diff.max(axis=rem)
        assert low.shape == (len(dims[i]), len(dims[j]))
        for k, x in enumerate(dims[i]):
            for h, y in enumerate(dims[j]):
                if low[k, h] < 0:
                    n += -int(low[k, h])*bound(x, y, hi)
                if high[k, h] > 0:
                    n += int(high[k, h])*bound(x, (D-y[0], D-y[1]), 32-lo)
    return n


def check_band(d):
    l, r = d["q"]
    delta = d["cut"]
    assert d["S"] == 24000 and 0 < delta < 16
    null = lower_endpoints(l, r, F(d["rho"], 10000))
    truth = tuple((2*i*l, 2*i*r) for i in range(1, 6))
    knots = tuple(zip(*d["knots"], strict=True))
    assert knots[0] == (0, 0) and knots[-1] == (D, D)
    assert all(x[0] < y[0] and x[1] < y[1] for x, y in zip(knots, knots[1:]))
    nextgate = dict.fromkeys("UMP", 0)
    margins = []
    near, far, any_edge = (0, delta), (delta, 32), (0, 32)
    for row in d["rows"]:
        mode = row["mode"]
        ((rank, i, j),) = row["edges"]
        assert rank == (3 if mode == "M" else 2)
        assert i == nextgate[mode] and i < j < len(knots)
        nextgate[mode] = j
        helper = tuple(knots[t] for t in (i, j) if 0 < t < len(knots)-1)
        if mode == "U":
            domains = [(truth, far, far), (helper, far, any_edge)]
        else:
            special = [near] if mode == "M" else [near, far]
            domains = [(v, e, any_edge) for v in (truth, helper) for e in special]
        fees = sum(charge(a, truth, *b) for a, b in zip(row["coeff"], domains, strict=True))
        for q, floor_value, goals in zip((l, r), null, row["goals"], strict=True):
            assert len(goals) == len(domains) and all(type(y) is int for y in goals)
            upper_fdr = (F(q*sum(goals), 5*UNIT) + F(fees, SCALE))/d["S"]
            gap = floor_value-ball(upper_fdr)
            assert gap > 0, (l, r, mode, q, gap)
            margins.append((floor(gap*10**12), floor(gap*UNIT*10**12/q)))
    assert set(nextgate.values()) == {len(knots)-1}
    return tuple(min(col) for col in zip(*margins))


def main():
    global PARTS, PANELS, DEGREE
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    if sys.argv[1:] not in ([], ["--fine"]):
        raise SystemExit("Use --fine or no options")
    ctx.prec = 160
    if sys.argv[1:]:
        PARTS, PANELS, DEGREE = 24, 9, 20
        ctx.prec = 224
    ctx.cap = DEGREE+4
    assert green([10**18]*PARTS) == F(1, 8)
    assert green([0]*PARTS) == 0
    assert green(list(range(PARTS))) == green(list(reversed(range(PARTS))))
    print("Panels", PARTS, "Taylor subpanels", PANELS, "remainder order", DEGREE, "bits", ctx.prec)
    print("Each gap is rounded down in units of 1e-12, conditional on the endpoint goals.")
    margins = []
    left = 50000
    total = 0
    for f in sorted(BASE.glob("band*.json"), key=lambda p: int(p.stem[4:].split("_")[0])):
        d = json.loads(f.read_text(encoding="utf-8-sig"))
        assert d["q"][0] == left < d["q"][1]
        absolute, ratio = check_band(d)
        left = d["q"][1]
        total += len(d["rows"])
        margins.append((absolute, ratio))
        print(*d["q"], "rows", len(d["rows"]), "gap", absolute, "relative", ratio, flush=True)
        path.cache_clear()
        bound.cache_clear()
        quantile.cache_clear()
    assert left == 614000 and total == 3980 and len(margins) == 79
    absolute, ratio = map(min, zip(*margins))
    assert absolute >= 3855870 and ratio >= 58429800
    print("PASS 79 bands, 3980 rows, 7960 endpoints, min absolute", absolute, "min relative", ratio)


if __name__ == "__main__":
    main()
