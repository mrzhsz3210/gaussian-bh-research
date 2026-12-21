"""Rank transitions in the one-sided Gaussian Simes bound.

Uses rigorous bounds on complete parameter boxes. The finite grid is a
partition, not a restriction on the correlation matrix. See crossings.md.
Only the Python standard library and python-flint are required.
"""

import sys
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement, pairwise

from flint import arb, ctx

from blocks import bernstein, best_simple
from global_bound import best, ceil, density, integral, optimum, quantile, real, tail

P = F(1, 20)
UNIT = 10**12
# The constants in this code also delimit the domains of the inequalities.
KMAX = 55
U = F(501, 10000)
DENSITY = F(1075, 1000)
TAIL = F(13, 1000)


def up(x):
    return -((-x * UNIT) // 1)


def fpanels(k, t, length, count):
    """Mass of min(1,k*v)-v in panels, plus the right tail."""
    z = quantile(P / k)
    assert t < z < t + length

    def excess(x):
        return density(x) - x * tail(x)

    p = real(P)
    base = excess(t) / p
    total = z - t + k * excess(z) / p - base
    last = total
    panels = []
    for i in range(1, count + 1):
        y = arb(i * length) / count
        e = excess(t + y) / p
        if t + y < z:
            new = total - y + base - e
        else:
            assert t + y > z
            new = (k - 1) * e
        assert last > new > 0
        panels.append((y, last - new))
        last = new
    return total, panels, last


def envelope(t, w, left, sigma_hi, sigma_lo, sub):
    """Density ratio for x>=t on a whole cell in d and in y.
    The shift is at most d*w. For w<=t the largest w suffices.
    The possible values of d*x start at left*t.
    """
    scale = (w * w / 2).exp() / sigma_lo
    if not w < t:
        return scale
    start = left * t

    def pair(a, b):
        gap = (a - w).max(w - b).max(arb(0))
        return (
            (-(gap**2) / (2 * sigma_hi**2)).exp()
            + (-((a + w) ** 2) / (2 * sigma_hi**2)).exp()
        ) / 2

    if w <= sigma_hi or start >= w:
        return scale * pair(start, start)
    step = (w - start) / sub
    val = arb(0)
    for i in range(sub):
        val = val.max(pair(start + i * step, start + (i + 1) * step))
    return scale * val


def universal(fine, kmax=KMAX, tail_limit=TAIL, density_ratio=DENSITY):
    """Check the orientation, large-d and density constants once."""
    M, N, sub = (300, 350, 30) if fine else (200, 250, 18)
    t = quantile(P)
    assert t > 1 and M % 25 == 0
    length = 5
    mass, panels, last = fpanels(kmax, t, length, N)
    data = [(y / arb(2).sqrt(), p) for y, p in panels]
    residual = (
        (kmax - 1) * (-length * t - arb(length) ** 2 / 4).exp() / (t + arb(length) / 2)
    )
    bounds = [0, 0, 0]
    for i in range(M):
        d1, d2 = arb(i) / M, arb(i + 1) / M
        s1, s2 = (1 - d1 * d1).sqrt(), (1 - d2 * d2).sqrt() if i + 1 < M else arb(0)
        large = i >= 24 * M // 25
        orient = last
        ratio = arb(0)
        for w, p in data:
            z = w * d2
            if z < t:
                orient += p * (tail((t - z) / s1) + tail((t + z) / s1)) / 2
            else:
                orient += p
            if not large:
                ratio += p * envelope(t, w, d1, s1, s2, sub)
        val = ceil(orient / mass, UNIT)
        bounds[0] = max(bounds[0], val)
        if large:
            bounds[1] = max(bounds[1], val)
        else:
            assert s2 > 0
            bounds[2] = max(bounds[2], ceil((ratio + residual / s2) / mass, UNIT))
    print("Universal tables, d/y/inner panels", M, N, sub, "units 1e-12", *bounds)
    assert all(F(z, UNIT) < v for z, v in zip(bounds, (U, tail_limit, density_ratio)))


def rank_loss(k, t, mesh, panels):
    """Lower mean of the smallest relative slope. Rows cover intervals
    [i/mesh,(i+1)/mesh] and a last interval [1/4,1).
    """
    assert mesh % 4 == 0
    _, rows, rest = fpanels(k, t, 4, panels)
    cuts = [(j, quantile(P * j / k)) for j in range(2, k)]
    weights = []
    zero = arb(0)
    for y in [zero] + [x for x, p in rows[:-1]]:
        if y.is_zero():
            rel = [density(x) * k / (density(t) * j) for j, x in cuts]
        else:

            def f(x, j, y=y):
                v = tail(x + y) * k / (real(P) * j)
                return (v * j).min(arb(1)) - v

            base = f(t, k)
            assert base > 0
            rel = [f(x, j) / base for j, x in cuts]
        weights.append(
            (
                y,
                [
                    (k - j, (x - t) * (x + t + y), -(x - t) * (x + t) / 2, v)
                    for (j, x), v in zip(cuts, rel)
                ],
            )
        )

    def slope(i, terms):
        # kappa^2=1+2g, kappa*beta=g, g=r/(1-r).
        g = arb(i) / (mesh - i)
        m = arb(k) / (k - 2)
        for gap, linear, baseline, v in terms:
            m = m.min(k * (1 - (baseline - g * linear).exp() * v) / gap)
        return m

    out = []
    for i in range(mesh // 4 + 1):
        if i == mesh // 4:
            mean = slope(i, weights[0][1])
        else:
            a = arb(i + 1) / (mesh - i - 1)
            b = arb(i + 1) ** 2 / (2 * (mesh**2 - (i + 1) ** 2))

            def factor(y, a=a, b=b):
                return (-a * t * y - b * y * y).exp()

            num, den = arb(0), arb(0)
            lo = arb(1)
            for (yr, p), (yl, terms) in zip(rows, weights):
                m = slope(i, terms)
                hi = factor(yr)
                assert m > 0
                num += m * p * hi
                den += p * lo
                lo = hi
            # The tail is nonnegative in the numerator.
            den += rest * lo
            mean = num / den
        assert mean > 0
        out.append(F(-ceil(-mean, UNIT), UNIT))
    return out


def rank_rows(k, t, mesh):
    """One upper-normalized integral for each rank and each r interval."""
    W = best(k, k, P, ctx.prec)
    width = mesh // 4
    out = []
    for j in range(2, k + 1):
        peak = optimum(k, j, P)
        cap = ceil(best(k, j, P, ctx.prec) / W, UNIT) if j < k else UNIT
        row = []
        for i in range(width + 1):
            r = arb(i + 1) / mesh
            if i < width and r < peak:
                row.append(min(cap, ceil(integral(k, j, P, r) / W, UNIT)))
            else:
                row.append(cap)
        assert all(0 < v <= UNIT for v in row)
        out.append(row)
    return W, out


@lru_cache(None)
def transition(j, ell):
    return j * (arb(j) / ell).log()


@lru_cache(None)
def rounded_transition_terms(j, mesh):
    """Upper interval masses in units of h/UNIT. Rows index a.
    The last row covers all a>=1/2.
    """
    factors = [transition(j, ell) for ell in range(2, j)]
    table = []
    for a in range(1, mesh // 2 + 1):
        c = arb(a) / (a + mesh)
        table.append([min(UNIT, ceil(c * x, UNIT)) for x in factors])
    table.append([UNIT] * (j - 2))
    return table


def prices(k, t, mesh, integrals):
    """For each lower endpoint in a=(s+v)/(1-r), return an upper
    bound on the charge for that cell and all higher cells.
    """
    width = mesh // 4 + 1
    table = [[0] * (k - 1) for _ in range(mesh // 2 + 1)]
    for j in range(3, k + 1):
        rows = rounded_transition_terms(j, mesh)
        for dst, src in zip(table, rows):
            for i, v in enumerate(src):
                dst[i] += v
    # Sum by parts before multiplying by the individual rank bounds.
    rows = []
    for j, vals in enumerate(table):
        dif = [x - y for x, y in pairwise(vals)]
        assert min(dif) >= 0 and vals[-1] == 0
        a = arb(j) / mesh
        damp = ceil((1 + a) * (-(t**2) * a * (1 + a / 2)).exp(), UNIT)
        rows.append(
            [
                damp * sum(c * row[i] for c, row in zip(dif, integrals[:-1]))
                for i in range(width)
            ]
        )
    for j in range(len(rows) - 2, -1, -1):
        rows[j] = [max(x, y) for x, y in zip(rows[j], rows[j + 1])]
    return [[F(z, UNIT**3 * 20 * k) for z in row] for row in rows]


def graph(k, mesh, t, W, loss, integrals, fee):
    n = k - 2
    b = F(1, n)
    tri = []
    for i, mu in enumerate(loss):
        a = F(integrals[-1][i], UNIT)
        assert a <= 1 and 0 < mu <= F(k, n)
        cap = a * (F(1, n) - mu / k)
        extra = max(DENSITY * fee[0][i], TAIL * a)
        charge = cap + a * U / n + extra
        assert charge <= F(1, n)
        b = min(b, (F(1, n) - charge) / 2, (F(1, n) - a * (F(1, n) - mu / (4 * k))) / 2)
        row = []
        for s in range(mesh // 2 + 1):
            j = min(s * mesh // (mesh - i), mesh // 2)
            prob = F(ceil(tail(t * (1 + arb(s) / (mesh - i))), UNIT), UNIT)
            row.append(up(cap + a * prob / n + fee[j][i] - F(1, n)))
        tri.append(row)
    v = max(
        tri[i][j + ell] + tri[j][i + ell] + tri[ell][i + j]
        for i, j, ell in combinations_with_replacement(range(mesh // 4 + 1), 3)
    )
    c = -F(v, 3 * UNIT)
    b = min(b, c / 2)
    assert 0 < b <= c / 2

    def bound(d):
        return d * (1 - 2 * b * max(0, d - 1) - (c - 2 * b) * max(0, 2 * d - k))

    points = [F(0), F(1), F(k, 2), F(k - 1)]
    for left, right, x, y in [
        (F(1), F(k, 2), 1 + 2 * b, 2 * b),
        (F(k, 2), F(k - 1), 1 + 2 * b + (c - 2 * b) * k, 2 * (c - b)),
    ]:
        vertex = x / (2 * y)
        if left < vertex < right:
            points.append(vertex)
    return 1 + F(ceil(W, UNIT), UNIT) * max(map(bound, points)), b, c


def refined(k, mesh, panels):
    assert 8 <= k <= KMAX and mesh % 4 == 0
    t = quantile(P)
    loss = rank_loss(k, t, mesh, panels)
    W, integrals = rank_rows(k, t, mesh)
    fee = prices(k, t, mesh, integrals)
    return graph(k, mesh, t, W, loss, integrals, fee)


def check(fine):
    ctx.prec = 160 if fine else 100
    universal(fine)
    print("k r n d mesh panels | b c (floors) | upper lower gap, units 1e-9")
    for k in range(32, 51):
        mesh = (400 if fine else 200) if k < 47 else (600 if fine else 400)
        panels = 200 if fine else 125
        high, b, c = refined(k, mesh, panels)
        _, r, n = best_simple(k, P)
        low = min(bernstein(k, r, n, P))
        print(
            k,
            r,
            n,
            k - r * (n + 1),
            mesh,
            panels,
            int(b * 10**9),
            int(c * 10**9),
            -((-high * 10**9) // 1),
            int(low * 10**9),
            (low - high) * 10**9 // 1,
            flush=True,
        )
        assert low > high + F(2, 1000)
    print("PASS rank transition bounds")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--fine"]):
        raise SystemExit("Run with assertions and either --fine or no arguments.")
    check(bool(sys.argv[1:]))
