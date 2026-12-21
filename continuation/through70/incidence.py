"""Build the negative-edge incidence certificate (see incidence.md).

All matrix arithmetic uses outward rounding on integer grids. Scalar
integrals and normal quantiles use python-flint. No optimizer is used.
"""

import sys
from fractions import Fraction as F
from functools import lru_cache

import numpy as np
from flint import arb, ctx

from crossings import P, fpanels, transition, universal
from global_bound import best, ceil, density, integral, optimum, quantile, real, tail
from seventy_layers import check_ranks, lower

S = 10**7
RTS = tuple(F(i, 40) for i in range(1, 11)) + (F(1, 3), F(1, 2), F(13, 20))
UTS = (2, 5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 55, 60, 65, 70)
HIGH = 70
U = F(501, 10000)
H = F(1077, 1000)
LARGE = F(15, 1000)


def divceil(a, d):
    return -((-a) // d)


def universal_prices(fine):
    """Constants used uniformly on all smaller dimensions and levels."""
    universal(fine, kmax=HIGH, tail_limit=LARGE, density_ratio=H)
    k = HIGH
    t = quantile(P)
    z = quantile(P / k)
    assert t * t > real(F(27, 10))
    c = z - t

    def i0(x):
        return density(x) - x * tail(x)

    def i1(x):
        return ((1 + x * x) * tail(x) - x * density(x)) / 2

    def i2(x):
        return ((x * x + 2) * density(x) - (x * x * x + 3 * x) * tail(x)) / 3

    mass = c + (k * i0(z) - i0(t)) / real(P)
    second = c**3 / 3 + (k * (i2(z) + 2 * c * i1(z) + c * c * i0(z)) - i2(t)) / real(P)
    assert 0 < second < real(F(29, 20)) * mass
    ratio = quantile(2 * P / k) / t
    assert (ratio - 1) * density(arb(1)) < real(F(1, 5))
    assert (k - 1) * i0(t + 4) / real(P) < mass / 100
    assert 1 - tail(t / 2 - arb(1) / 2) > real(F(31, 50))
    print(
        "F second moment, quantile loss (ceilings, 1e-9)",
        ceil(second / mass, 10**9),
        ceil((ratio - 1) * density(arb(1)), 10**9),
    )


def maximum(k, u, a, b, W):
    peak = optimum(k, u, P)
    if real(b) < peak:
        val = integral(k, u, P, real(b))
    elif peak < real(a):
        val = integral(k, u, P, real(a))
    else:
        val = best(k, u, P, ctx.prec)
    return min(S, ceil(val / W, S))


def line(k, fine, W):
    """Bound the integrated intercept of a line majorizing the last rank."""
    t = quantile(P)
    mesh = 160 if fine else 100
    ngrid = 160 if fine else 100
    _, rows, last = fpanels(k, t, 4, ngrid)
    cuts = [(j, quantile(P * j / k)) for j in range(2, k + 1)]
    abscissae = [arb(0)] + [y for y, _ in rows]
    masses = [p for _, p in rows] + [last]

    def factors(y):
        if y.is_zero():
            rel = [k * density(x) / (j * density(t)) for j, x in cuts]
        else:

            def f(x, j):
                v = tail(x + y) * k / (real(P) * j)
                return (v * j).min(arb(1)) - v

            base = f(t, k)
            assert base > 0
            rel = [f(x, j) / base for j, x in cuts]
        return [
            (v * (-(x * x - t * t) / 2).exp(), (x - t) * (x + t + y))
            for v, (j, x) in zip(rel, cuts)
        ]

    table = [factors(y) for y in abscissae]
    out = 0
    for i in range(mesh // 4 + 1):
        left = F(i, mesh)
        right = F(i + 1, mesh) if i < mesh // 4 else F(1)
        a = real(left) / (1 - real(left))
        at = maximum(k, k, left, right, W)
        slope = min(F(5, 4), F(S, at))
        assert at * slope <= S
        g = real(slope)
        if right < 1:
            b = real(right)
            h = b / (1 - b)
            v = b * b / (2 * (1 - b * b))
            den = integral(k, k, P, b) / (
                b / (1 - b * b).sqrt() * density(((1 + b) / (1 - b)).sqrt() * t)
            )
            assert den > 0
        num = arb(0)
        for y, terms, mass in zip(abscissae, table, masses):
            edge = arb(0)
            for j, (value, ell) in enumerate(terms):
                edge = edge.max(value * (-a * ell).exp() - g * j / (k - 2))
            if right == 1:
                ratio = edge
                break
            num += edge * mass * (-h * t * y - v * y * y).exp()
        if right < 1:
            ratio = num / den
        out = max(out, ceil(ratio * at, 1))
    assert 0 < out <= S // 80
    return out


def geometry(k, mesh):
    left = [F(j, mesh) for j in range(mesh // 4)] + [
        F(1, 4),
        F(1, 3),
        F(1, 2),
        F(13, 20),
    ]
    right = left[1:] + [F(1)]
    W = best(k, k, P, ctx.prec)
    rows = [
        [maximum(k, u, x, y, W) for x, y in zip(left, right)] for u in range(2, k + 1)
    ]
    I = np.array(rows, np.int64)
    assert 0 < I.min() <= I.max() <= S
    assert I[-1, -1] * 100 < S and I[-1, -3:].max() * 100 < 58 * S
    return W, left, right, I


def moments(k, u, r, count):
    t, z = quantile(P * u / k), quantile(P / k)
    b = real(r)
    g = b / (1 - b)
    v = real(P * u / k)

    def prim(y):
        x = t + y
        return (density(x) - x * tail(x)) / v

    base = prim(0)
    end = z - t + u * prim(z - t) - base
    a = [arb(0)] * 4
    left = arb(0)
    prev = arb(0)

    def expo(y):
        return (-g * t * y - b * b * y * y / (2 * (1 - b * b))).exp()

    for i in range(1, count + 1):
        y = arb(4 * i) / count
        value = prim(y)
        if y < z - t:
            cum = y + value - base
        else:
            assert y > z - t
            cum = end - (u - 1) * value
        assert cum > prev
        mass = (cum - prev) * expo(y)
        for j in range(4):
            a[j] += mass * left ** (j + 1)
        left = y
        prev = cum
    # lower bound for integral (1-exp(-cy)) using y left and other factors at the right
    denom = integral(k, u, P, b) / (
        b / (1 - b * b).sqrt() * density(((1 + b) / (1 - b)).sqrt() * t)
    )
    assert 0 < a[0] and denom > 0
    return [q / denom for q in a]


def tilts(k, mesh, t, right, fine):
    U = [u for u in UTS if u <= k]
    M = np.full((2, mesh // 2 + 1, len(U), len(RTS) + 1), S, dtype=np.int64)
    for u0, u in enumerate(U):
        for rr, r in enumerate(RTS):
            weights = moments(k, u, r, 320 if fine else 200)
            for j in range(1, mesh // 2 + 1):
                a = arb(j) / mesh
                for tag in [0, 1]:
                    c = a * (1 + a) * t / (tag + 1)
                    v = c * (
                        weights[0]
                        - c
                        / 2
                        * (weights[1] - c / 3 * (weights[2] - c / 4 * weights[3]))
                    )
                    if not tag:
                        v /= 2
                    M[tag, j, u0, rr] = min(S, ceil(1 - v, S))
    assert M.min() >= 0
    uidx = np.searchsorted(U, np.arange(2, k + 1), side="right") - 1
    ridx = np.array([sum(x > z for z in RTS) for x in right])
    return M[:, :, uidx, :][:, :, :, ridx]


def bins(k, mesh, t, fine):
    num = mesh // 2 + 1
    v = np.zeros((num, k - 2, k - 1), np.int64)
    damp = np.zeros((2, num, k - 2), np.int64)
    for i in range(num):
        a = arb(i) / mesh
        aa = arb(i + 1) / (mesh + i + 1)
        for jj, j in enumerate(range(3, k + 1)):
            for u in range(2, j):
                v[i, jj, u - 2] = (
                    S
                    if i == num - 1
                    else min(
                        S,
                        ceil(
                            aa
                            * transition(j, u)
                            / (1 + aa * transition(j, u) / (2 * j)),
                            S,
                        ),
                    )
                )
            x = quantile(P * j / k)
            for tag in [0, 1]:
                var = 1 - a * a * arb(3) / 8 if not tag else arb(1)
                damp[tag, i, jj] = ceil(
                    (1 + a)
                    / var.sqrt()
                    * (-x * x / 2 * ((1 + a) ** 2 / var - 1)).exp(),
                    S,
                )
    assert 0 <= damp.min() <= damp.max() <= S and 0 <= v.min() <= v.max() <= S
    return v, damp


def charge(k, tilt, damping, bands, I, start, stop):
    # Sum by parts, upper bound the integrated weights and take differences
    # only after making the bounds nondecreasing.  The inner dimension is u.
    T = divceil(I[None] * tilt, S)
    T = np.minimum.accumulate(T[:, ::-1, :], axis=1)[:, ::-1, :]
    dif = np.diff(T, axis=1, prepend=np.zeros_like(T[:, :1, :]))
    terms = divceil(damping[:, start:stop, None] * bands[:, start:stop, :], S)
    coeff = terms.sum(axis=1)
    assert 0 <= dif.min() <= dif.max() <= S
    assert 0 <= coeff.min() <= coeff.max() <= k * S
    assert np.all(np.diff(coeff, axis=1) <= 0)
    assert k * k * S * S < 2**63
    # Sum of dif over u is at most S, all factors nonnegative.
    out = np.sum(coeff[:, :, None] * dif, axis=1)
    return divceil(out * (k - 2), 20 * k * S)


def tables(k, mesh, fine):
    """Entries are upper bounds, scaled by S, in units W/(k-2)."""
    t = quantile(P)
    W, left, right, I = geometry(k, mesh)
    cap = line(k, fine, W)
    band, damp = bins(k, mesh, t, fine)
    m = mesh // 4
    assert len(right) == m + 4
    cut = 2 * k // 3
    split = cut - 2
    price3 = np.zeros((mesh // 2 + 1, len(right)), np.int64)
    price2 = np.zeros_like(price3)
    for z, start, stop in [(quantile(P * cut / k), 0, split), (t, split, k - 2)]:
        shifts = tilts(k, mesh, z, right, fine)
        price3[:, :m] += charge(
            k, shifts[0, :, :, :m], damp[0], band, I[:, :m], start, stop
        )
        price3[:, m:] += charge(
            k, shifts[0, :, :, m:], damp[1], band, I[:, m:], start, stop
        )
        price2 += charge(k, shifts[1], damp[1], band, I, start, stop)
    endpoint = np.array(
        [ceil(tail(t * (1 + arb(i) / mesh)), S) for i in range(mesh // 2 + 1)], np.int64
    )
    price3 += cap + endpoint[:, None]
    # Maximum valid for this and all larger a.  Rounding the lower endpoint
    # of either of the other two edges down cannot improve a charge.
    price3 = np.maximum.accumulate(price3[::-1], axis=0)[::-1]
    return W, cap, left, price3, price2


def triangle3(mesh, left, prices, lam):
    """All three pairs negative. Positions in the last four r cells can
    have lower endpoints not integral in the fine mesh. Round down.
    """
    size = len(left)
    indices = np.arange(size)
    d = np.array([int(q * mesh) for q in left], dtype=np.int64)
    ids = np.minimum(
        np.arange(2 * mesh + 1)[None, :] * mesh // (mesh - d[:, None]), mesh // 2
    )
    cost = (
        prices[ids, indices[:, None]]
        - np.array([int(q * lam * S) for q in left], np.int64)[:, None]
    )
    best_value = 0
    for i in range(size):
        j = indices[i:, None]
        l = indices[None, i:]
        totals = cost[i, d[j] + d[l]] + cost[j, d[i] + d[l]] + cost[l, d[i] + d[j]]
        best_value = max(best_value, int(totals.max()))
    return F(best_value, S)


def small_ratio(r, a):
    """Cosh bound for two edges both of magnitude below 1/4."""
    D = 1 / (8 * (1 + r))
    beta = F(29, 20) / (2 * (1 + r) * (1 - D))
    gap = max(F(0), 1 - F(27, 10) * (1 + a) ** 2 * (1 - beta))
    u = gap * D / (2 * (1 - D))
    assert 0 <= u < 1
    return 1 / (1 - u)


def triangle2(mesh, C, left, fees, lam, k):
    base = C + U
    # Both nonnegative regression slopes. Then just one negative slope.
    two = 2 * (1 + C) - F(2, 5) + lam
    ordinary = base + H * F(int(fees.max()), S)
    large = base + LARGE * (k - 2)
    # The nonnegative slope in the second case has passing cost <= 0.725.
    two = max(two, C + F(29, 40) + max(ordinary, large))
    # Both slopes negative, one or both edge magnitudes at least 1/4.
    coarse = base + H * F(int(fees[:, mesh // 4 :].max()), S)
    tiny = base + max(H * F(int(fees[:, -1].max()), S), LARGE * (k - 2) / 100)
    two = max(two, coarse + ordinary - lam / 4, tiny + max(ordinary, large))
    # Use the finer exponential-moment bound at small r and s.  Independently
    # round down r and a to 1/1000 and 1/200. This increases the result.
    rmesh = 1000
    amesh = 200
    r = np.array([int(x * rmesh) for x in left[: mesh // 4]], dtype=np.int64)
    a = np.arange(mesh // 2 + 1) * amesh // mesh
    grid = cosh_grid()
    beta = grid[a[:, None], r[None, :]]
    charge = divceil(beta * fees[:, : mesh // 4], S)
    scale = int(lam * S) * r[None, :] * amesh + int(lam * S) * a[:, None] * (
        rmesh - r[None, :]
    )
    deduction = scale // (2 * amesh * rmesh)
    return max(two, 2 * (base + F(int((charge - deduction).max()), S)))


@lru_cache(None)
def cosh_grid():
    return np.array(
        [
            [divceil(small_ratio(F(i, 1000), F(j, 200)) * S, 1) for i in range(251)]
            for j in range(101)
        ],
        np.int64,
    )


def graph(k, v0, v1, v2, v3, lam):
    """Mean over triples, using the degree inequality in the complement."""
    v2 = max(v2, v3)
    c = min((3 * v2 - 2 * v3 - v0) / 3, 2 * v2 - v3 - v1)
    value = max(v0, v1, v2, v3)
    if c > 0:
        a = 3 * (v2 - v3) + 3 * c / (k - 2)
        b = 3 * c * (k - 1) / (k - 2)
        value = min(value, v3 + a * a / (4 * b))
    return (k - 1) * value / 3 + lam


def bound(k, mesh, fine, verbose=False):
    W, cap, left, tr3, tr2 = tables(k, mesh, fine)
    C = F(cap, S)
    options = []
    for lam in (F(0), F(23, 100)):
        v3 = triangle3(mesh, left, tr3, lam)
        v2 = triangle2(mesh, C, left, tr2, lam, k)
        multiplier = graph(k, 3 * lam, 1 + C + 2 * lam, v2, v3, lam)
        options.append((multiplier, lam, v2, v3))
    mult, lam, v2, v3 = min(options)
    if verbose:
        print(
            "W and triangle options",
            ceil(W, 10**9),
            [[round(float(x), 6) for x in o] for o in options],
        )
    return (
        ceil(1 + W * real(mult), 10**9),
        cap,
        int(100 * lam),
        divceil(S * v2, 1),
        divceil(S * v3, 1),
    )


def run(fine):
    ctx.prec = 160 if fine else 100
    universal_prices(fine)
    if not fine:
        check_ranks()
    print("k r n m u mesh | cap lambda v2 v3 | upper lower gap")
    for k in range(51, HIGH + 1):
        mesh = choose_mesh(k, fine)
        low, r, n, m, u = lower(k, fine)
        high, cap, priced, v2, v3 = bound(k, mesh, fine)
        print(
            k, r, n, m, u, mesh, cap, priced, v2, v3, high, low, low - high, flush=True
        )
        assert low > high + 2000000
    print("PASS rank incidence and partial layers for 51 through 70")


def choose_mesh(k, fine):
    if k <= 62:
        return 480 if fine else 320
    if k <= 67:
        return 600 if fine else 400
    return 960 if fine else 800


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--fine"]):
        raise SystemExit("Run with assertions and either --fine or no arguments.")
    run(bool(sys.argv[1:]))
