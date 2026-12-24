"""Prior hits, in units D/(K-2), with a conditional capacity on the rank."""

import itertools
import time
from fractions import Fraction as F

import numpy as np
from flint import arb, ctx
from global_bound import best, ceil, density, integral, optimum, quantile, real, tail

from last import D, P
from support import V

# Columns above .4 are longer, where the magnitude bound is most useful.
SIDE = F(2, 5)
W = 10**7
STEPS = 150


def up(v, w):
    return -((-v) // w)


def problem(k, fine):
    radial = (
        (480 if fine else 400)
        if k in (73, 74, 75) or k >= 83
        else (400 if fine else 320)
    )
    mesh = 4 * radial
    left = [F(i, radial) for i in range(int(SIDE * radial))] + [
        SIDE,
        F(17, 40),
        F(45, 100),
        F(19, 40),
        F(1, 2),
        F(11, 20),
        F(3, 5),
        F(13, 20),
        F(3, 4),
        F(4, 5),
    ]
    right = left[1:] + [F(1)]
    return mesh, radial, left, right


def ranks(k, left, right):
    # Integral maxima over the r interval
    table = []
    for u in range(2, k + 1):
        p = optimum(k, u, P)
        row = []
        for x, y in zip(left, right):
            if real(x) > p:
                v = integral(k, u, P, real(x))
            elif real(y) < p:
                v = integral(k, u, P, real(y))
            else:
                v = best(k, u, P, ctx.prec)
            row.append(ceil(v / real(D), V))
        table.append(row)
    a = np.array(table, np.int64)
    assert 0 < a.min() <= a.max() < 2 * V
    return a


def panel_data(k, u, n):
    t, z = quantile(P * u / k), quantile(P / k)

    def excess(x):
        return (density(x) - x * tail(x)) / real(P * u / k)

    total = z - t + u * excess(z) - excess(t)
    rem = total
    weights = []
    for i in range(1, n + 1):
        y = arb(4 * i) / n
        if t + y < z:
            v = total - y + excess(t) - excess(t + y)
        else:
            assert t + y > z
            v = (u - 1) * excess(t + y)
        assert v > 0 and v < rem
        weights.append(rem - v)
        rem = v
    return weights, rem


def intercept(k, left, right, I, fine):
    # sup int B(y) w_K(y) dy / D at slope one
    n = 140 if fine else 96
    M = 80 if fine else 60
    ts = [quantile(P * j / k) for j in range(2, k + 1)]
    t = ts[-1]
    weights, rem = panel_data(k, k, n)
    weights.append(rem)
    # B(y) and normalized w_K. At y=0 use right limit.
    table = []
    for i in range(n + 1):
        y = arb(4 * i) / n
        if i:
            z = tail(t + y) / real(P)
            base = (z * k).min(arb(1)) - z
        row = []
        for u, x in enumerate(ts, 2):
            v = tail(x + y) / real(P * u / k)
            ratio = (
                ((u * v).min(arb(1)) - v) / base
                if i
                else (density(x) / density(t)) * k / u
            )
            row.append(
                (
                    ratio * (-(x * x - t * t) / 2).exp(),
                    -(x - t) * (x + t + y),
                    arb(u - 2) / (k - 2),
                )
            )
        table.append(row)
    edges = [F(j, M) for j in range(M // 4 + 1)] + [F(3, 10), F(7, 20), F(2, 5), F(1)]
    caps = []
    for a, b in itertools.pairwise(edges):
        g = real(a / (1 - a))
        if b == 1:
            frac = max(ceil(x * (g * y).exp() - f, W) for x, y, f in table[0])
        else:
            v = real(b)
            den = integral(k, k, P, v) / (
                v / (1 - v * v).sqrt() * density(((1 + v) / (1 - v)).sqrt() * t)
            )
            total = arb(0)
            for i, row in enumerate(table):
                y = arb(4 * i) / n
                h = max(ceil(x * (g * e).exp() - f, W) for x, e, f in row)
                total += (
                    h
                    * weights[i]
                    * (-v / (1 - v) * t * y - v * v * y * y / (2 * (1 - v * v))).exp()
                )
            frac = ceil(total / den, 1)
        caps.append(frac)
    out = np.array(
        [
            max(d for u, v, d in zip(edges, edges[1:], caps) if a < v and b > u)
            for a, b in zip(left, right)
        ],
        np.int64,
    )
    ans = up(I[-1] * out, W)
    assert ans.max() < V // 8 and ans.min() >= 0
    return ans


def kernel(k, right, mesh, fine):
    # At right endpoints in r, lower u, evaluate mean 1-exp(-c*y)
    n = 300 if fine else 188
    edges = [F(i, 40) for i in range(1, 17)] + [F(1, 2), F(13, 20), F(4, 5)]
    ends = list(range(2, k, 3)) + [k]
    g = 10**8
    values = []
    for u in ends:
        x = quantile(P * u / k)
        wt, _ = panel_data(k, u, n)
        for b in edges:
            r = real(b)
            den = integral(k, u, P, r) / (
                r / (1 - r * r).sqrt() * density(((1 + r) / (1 - r)).sqrt() * x)
            )
            alpha = r / (1 - r) * x
            beta = r * r / (2 * (1 - r * r))

            def mass(i, wt=wt, alpha=alpha, beta=beta, den=den):
                y = arb(4 * i) / n
                return -ceil(-wt[i - 1] * (-alpha * y - beta * y * y).exp() / den, g)

            values.append([mass(i) for i in range(1, n + 1)])
    mt = np.array(values, np.int64).T
    assert mt.min() >= 0 and mt.sum(axis=0).max() <= g and g * g < 2**63
    uidx = np.searchsorted(ends, np.arange(2, k + 1), side="right") - 1
    ridx = np.array([sum(v < r for v in edges) for r in right])
    cols = np.where(
        ridx[None, :] == len(edges), -1, uidx[:, None] * len(edges) + ridx[None, :]
    )

    def build(z, tri):
        def row(j):
            a = arb(j) / mesh
            step = (-a * (1 + a) * z * (4 if tri else 2) / n).exp()
            res = [0]
            p = step
            for i in range(1, n):
                res.append(g - ceil(p, g))
                p *= step
            return res

        terms = np.array([row(j) for j in range(mesh // 2 + 1)], np.int64)
        assert terms.min() >= 0
        out = W - (terms @ mt) // (g * g // W * (2 if tri else 1))
        assert out.min() > 0
        return np.column_stack((out, np.full(len(out), W, np.int64)))[:, cols]

    return build


def windows(k, mesh):
    # Upper bound on length in probability coordinates, divided by p/k
    n = mesh // 2 + 1
    J = np.arange(3, k + 1, dtype=np.int64)
    u = np.arange(2, k + 1, dtype=np.int64)
    t = np.array(
        [[ceil((arb(int(j)) / int(l)).log(), W) if j > l else 0 for l in u] for j in J],
        np.int64,
    )
    a = np.arange(1, n + 1, dtype=np.int64)
    v = up(t[None] * a[:, None, None], (mesh + a)[:, None, None])
    out = np.minimum(W, up((2 * W * J[None, :, None]) * v, 2 * W + v))
    out[-1] = (J[:, None] > u[None, :]) * W
    assert out.min() == 0 and (np.diff(out, axis=2) <= 0).all()
    return out


def attenuation(k, mesh, var):
    t = [quantile(P * j / k) for j in range(3, k + 1)]
    out = []
    for j in range(mesh // 2 + 1):
        a = arb(j) / mesh
        v = 1 - a * a * real(var)
        c = (1 + a) / v.sqrt()
        out.append([min(W, ceil(c * (-x * x * (c * c - 1) / 2).exp(), W)) for x in t])
    return np.array(out, np.int64)


def pay(k, theta, cap, bands, start, end, I, damping):
    # theta = 1-exp correction (upper bound on mean tilt).
    fees = up(bands[:, start:end] * damping[:, start:end, None], W).sum(axis=1)
    coeff = -np.diff(fees, axis=1, append=np.zeros_like(fees[:, :1]))
    assert 0 <= coeff.min() and fees.max() <= k * W
    tilted = up(theta * I[None], W)
    tilted = np.minimum.accumulate(tilted[:, ::-1], axis=1)[:, ::-1]
    # Sum coeff*min(tilted_u, cap+(1-F)*tilted_K) over u, extending
    # step by step as F decreases. No recomputation of the whole sum.
    assert k * k * W * 2 * V < 2**63
    a = tilted[:, -1].copy()
    L = np.maximum(0, tilted - cap[None, None])
    assert a.min() > 0
    n, _, m = tilted.shape
    index = up(L * STEPS, a[:, None])  # first offset where tilted becomes active
    assert index.max() <= STEPS
    index += (STEPS + 1) * (
        np.arange(n)[:, None, None] * m + np.arange(m)[None, None, :]
    )

    def cumulative(weight):
        bucket = np.zeros((n * m * (STEPS + 1),), np.int64)
        np.add.at(bucket, index.ravel(), np.broadcast_to(weight, index.shape).ravel())
        return bucket.reshape(n, m, STEPS + 1).cumsum(axis=2)

    count = cumulative(coeff[:, :, None])
    small = cumulative(coeff[:, :, None] * tilted)
    e = cap[None, :, None] + up(a[:, :, None] * np.arange(STEPS, -1, -1), STEPS)
    fees = small[:, :, ::-1] + (fees[:, 0, None, None] - count[:, :, ::-1]) * e
    fees = up(fees * (k - 2), 20 * k * W)
    return fees


def build(k, fine, echo=False):
    timer = time.time()
    mesh, _radial, left, right = problem(k, fine)
    I = ranks(k, left, right)
    if echo:
        print("integrals", time.time() - timer)
    c = intercept(k, left, right, I, fine)
    if echo:
        print("cap", time.time() - timer, c.max())
    kernel_for = kernel(k, right, mesh, fine)
    if echo:
        print("kernel", time.time() - timer)
    bands = windows(k, mesh)
    d0 = attenuation(k, mesh, F(0))
    d3 = attenuation(k, mesh, F(17, 40))
    if echo:
        print("attenuation", time.time() - timer)
    tris = pairs = None
    cut = 2 * k // 3
    split = np.searchsorted(left, F(3, 20))
    for a, b in [(0, cut - 2), (cut - 2, k - 2)]:
        z = quantile(P * (b + 2) / k)
        th = kernel_for(z, True)
        X = np.concatenate(
            (
                pay(k, th[:, :, :split], c[:split], bands, a, b, I[:, :split], d3),
                pay(k, th[:, :, split:], c[split:], bands, a, b, I[:, split:], d0),
            ),
            axis=1,
        )
        if tris is None:
            tris = X
        else:
            tris += X
        th = kernel_for(z, False)
        X = pay(k, th, c, bands, a, b, I, d0)
        if pairs is None:
            pairs = X
        else:
            pairs += X
        if echo:
            print(a, b, time.time() - timer)
    if echo:
        for i in [0, 10, 18, 23, 30, 40, 48, 55, 59]:
            print(
                left[i],
                np.round(tris[:, i, ::20].max(axis=0) / V, 4),
                np.round(pairs[:, i, ::20].max(axis=0) / V, 4),
            )
    return I, c, tris, pairs
