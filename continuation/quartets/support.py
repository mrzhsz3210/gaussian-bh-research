"""Densities of entering coordinates and conditional support from a fourth."""

import itertools
from fractions import Fraction as F

import numpy as np
from crossings import envelope, fpanels
from flint import arb
from global_bound import ceil, quantile, real, tail

from last import HI, P

V = 10**6
EDGE = F(29, 100)
GI = tuple(range(4, 17))


# Caps indexed by maximum r in [0, 4/40), [4/40,5/40), ...
def projections(t, y, R, star):
    # Each g=Sigma^{-1}(t*ones+y*e_i) is nonnegative. Allow one or
    # two external nonnegative correlations of size <= EDGE.
    if star:
        if y > arb(11) / 4:
            return [arb(1)] * len(LINKS)
        a = (1 + 2 * R) / (1 - 2 * R * R)
        A = 1 / (1 - 2 * R * R)
        b = 1 + R * a
        B = R / (1 - 2 * R * R)
    else:
        a = b = 1 / (1 - 2 * R)
        A = (1 - R) / ((1 + R) * (1 - 2 * R))
        B = R / ((1 + R) * (1 - 2 * R))
    out = []
    for x in LINKS:
        if x[-1] == F(1):
            out.append(arb(1))
            continue
        cut = t - real(x[2]) * (a * t + A * y) - real(sum(x[:2])) * (b * t + B * y)
        out.append(tail(cut) if cut > 0 else arb(1))
    return out


CUTOFF = (F(0), F(17, 100), EDGE, F(1))
LINKS = list(itertools.combinations_with_replacement(CUTOFF, 3))


def data(fine):
    M, N = (500, 400) if fine else (300, 250)
    t = quantile(P)
    mass, panels, last = fpanels(HI, t, 5, N)
    rem = (HI - 1) * (-5 * t - arb(25) / 4).exp() / (t + arb(5) / 2)
    nrows = 99 * M // 100
    den = arb(2).sqrt()
    F0 = np.array(
        [ceil(p / mass, V * 1000) for y, p in panels] + [ceil(last / mass, V * 1000)],
        np.int64,
    )
    # weighted upper matrix, final entry includes a worst-case tail
    mat = np.zeros((nrows, N + 1), np.int64)
    weights = [(p / mass, y / den) for y, p in panels]
    for i in range(nrows):
        d = arb(i) / M
        b = arb(i + 1) / M
        s1 = (1 - d * d).sqrt()
        s2 = (1 - b * b).sqrt()
        H = [p * envelope(t, w, d, s1, s2, 20) for p, w in weights] + [
            rem / (mass * s2)
        ]
        mat[i] = [ceil(v, V * 1000) for v in H]
    assert (mat.sum(axis=1) < 2 * V * 1000).all()
    proj = []
    for star in [False, True]:
        rows = []
        for i in GI:
            v = arb(i) / 40
            table = np.array(
                [[ceil(p, V) for p in projections(t, y, v, star)] for y, m in panels]
                + [[V] * len(LINKS)],
                np.int64,
            )
            H = F0[None] if not star else mat[: ceil(v * den * M, 1)]
            dist = (H @ table).max(axis=0)
            result = (-((-dist) // (V * 1000))).clip(max=V)

            rows.append(result)
        proj.append(rows)
    # Very small residual standard deviation, d >= .99. Upper bound
    # of passing at the last rank, even if (q,r) vary.
    s = (1 - (arb(99) / 100) ** 2).sqrt()

    def pass_bound(x):
        loss = last
        for y, p in panels:
            w = y / den
            loss += p * (
                (tail((x - w) / s) + tail((x + w * arb(99) / 100) / s)) / 2
                if w < x
                else (1 + real(P)) / 2
            )
        return ceil(loss / mass, V)

    exception = pass_bound(t)
    # This branch does not come from a rank window. Recheck it at half level.
    assert 2 * pass_bound(quantile(P / 2)) <= exception
    return np.array(proj), M, exception
