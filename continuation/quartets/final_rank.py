"""Upper probabilities for a final rank to be supported by a given third index."""

from fractions import Fraction as F

import numpy as np
from flint import arb
from global_bound import ceil, quantile, real, tail

from last import P, R, S
from prior import up
from support import EDGE, V


def orientation(prices, fine):
    n, _low, base, weights = prices

    # Total price, base and one orientation pair divided by D/N
    def integrate(x):
        return up(base * V + weights @ x, S)

    sieve = 200 if fine else 120
    t = quantile(P)
    out = []
    for a in [F(0), F(1, 25), F(2, 25), F(3, 25), F(4, 25)]:
        tab = []
        for ind in range(sieve):
            d = arb(ind) / sieve
            b = arb(ind + 1) / sieve
            sd = (1 - d * d).sqrt()
            rows = []
            for i in range(1, 4 * n + 1):
                h = real(1 + a) * t
                w = arb(i) / n / arb(2).sqrt()
                rows.append(
                    ceil((tail((h - w * b) / sd) + tail((h + w * b) / sd)) / 2, V)
                    if h > w * b
                    else V
                )
            rows.append(V)
            tab.append(integrate(np.array(rows, np.int64)))
        out.append(np.max(tab, axis=0))
    return np.array(out)


def positive(prices, fine):
    n, _low, base, weights = prices
    t = quantile(P)

    # single ordinary slope, anchors negative r, links b>=0 and -s.
    # r in a slice from R, s >= bottom, b <= min(r, maximum)
    def charge(index, bottom, maximum, links):
        right = R[index + 1] if index + 1 < len(R) else F(1)
        if right == 1:
            return up((base[index] + weights[index].sum()) * V, S)
        costs = []
        if links == 1:
            b = min(right, maximum)
            alpha = max(0, b - bottom) / (1 - right)
            gamma = [
                max(0, b - R[index] * bottom) / (1 - right**2),
                max(0, b * right - bottom) / (1 - right**2),
            ]
        else:
            alpha = 2 * maximum / (1 - right)
            gamma = [maximum / (1 - right)] * 2
        for x in gamma:

            def p(i, x=x):
                cut = real(1 - alpha) * t - real(x) * i / n
                return ceil(tail(cut), V) if cut > 0 and alpha < 1 else V

            costs.append([p(i) for i in range(1, 4 * n + 1)] + [V])
        score = np.array(costs, np.int64).sum(axis=0)
        return up(2 * base[index] * V + weights[index] @ score, 2 * S)

    out = np.array(
        [
            [
                [charge(i, s, b, 1) for i in range(len(R))]
                for s in [
                    F(0),
                    F(1, 20),
                    F(2, 20),
                    F(3, 20),
                    F(4, 20),
                    F(5, 20),
                    F(6, 20),
                ]
            ]
            for b in [EDGE, F(1)]
        ]
    )
    # special b>=r case both slopes nonnegative but b<=EDGE
    weak = np.array([charge(i, F(0), EDGE, 2) for i in range(len(R))])
    return out, weak


def trios(prices, fine):
    n, _low, base, w = prices
    t = quantile(P)
    grid = 600 if fine else 400

    def row(i):
        a = arb(i) / grid
        z = (1 + a) * t
        tail0 = tail(z)
        return [ceil((tail0 + tail(z + a * j / n)) / 2, V) for j in range(4 * n + 1)]

    values = np.array([row(i) for i in range(grid // 2 + 1)], np.int64)
    return up(base * V + values @ w.T, S), grid


def single(prices, fine):
    n, lo, base, weights = prices
    # alpha >= 1 forces the two upper thresholds to have nonpositive sum.
    # alpha <= 1/2 gives a nonnegative sum of lower thresholds if y <= 2t.
    results = []
    for j, r in enumerate(R):
        p = np.full(weights.shape[1], V, np.int64)
        if r > 0:
            # On [1/2,1], length divided by a lower bound on sigma
            # has its maximum at an endpoint.
            G = real((1 - r) / (1 + r))
            bottom = (1 - G / 4).sqrt()
            top = (1 - G).sqrt()
            for i in range(lo, 4 * n):
                y = arb(i + 1) / n
                a = (arb(171) / 200 + y / 2) / bottom
                b = y / 2 / top
                p[i] = (
                    max(V // 2, ceil(1 - 2 * tail(a.max(b) / 2), V))
                    if y <= arb(328) / 100
                    else V
                )
        results.append(up(base[j] * V + weights[j] @ p, S))
    return np.array(results, np.int64)
