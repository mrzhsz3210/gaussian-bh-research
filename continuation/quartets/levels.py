"""Combine three prices; bound one affine family for each triangle type."""

import itertools
from fractions import Fraction as F

import numpy as np
from global_bound import ceil, real

from last import R
from prior import STEPS, problem, up
from satellites import BOUNDS
from support import CUTOFF, GI, V


def estimate(k, fine, tables):
    (
        (I, _cap, E, J),
        (_proj, ratio, levels, grid, exception),
        (pos, weak, final, trios, gtrio, highs),
    ) = tables
    mesh, _radial, left, right = problem(k, fine)
    n = len(left)
    assert all((b * mesh).denominator == 1 for b in left)
    assert all(v in left for v in R if v <= F(2, 5))
    assert np.all(np.diff(E, axis=2) <= 0) and np.all(np.diff(J, axis=2) <= 0)
    assert np.all(np.diff(ratio, axis=1) <= 0)
    assert np.all((0 <= ratio) & (ratio <= 2 * V))
    assert (levels[0] == [0, 0]).all()
    seg = np.array([sum(x >= v for v in R) - 1 for x in left])
    mag = np.array([int(x * mesh) for x in left], np.int64)
    idx = np.arange(n)
    slope = np.arange(mesh // 2 + 1, dtype=np.int64)
    a = slope[:, None]

    r = mag[None, :]
    three = trios[slope[:, None] * gtrio // mesh, seg[None, :]]
    two = final[np.minimum(4, slope * 25 // mesh)[:, None], seg[None, :]]
    # Maximal fees at this or any greater slope
    T = np.maximum.accumulate((E + three[:, :, None])[::-1], axis=0)[::-1]

    # Select a lower bound on d and an applicable tilted envelope.
    def correction(dmin):
        factor = np.full_like(a + r, 2 * V)
        # independent rounding of lower bounds
        for (ri, ai), tab in zip(levels, ratio):
            ok = (r * 100 >= ri * mesh) & (a * 100 >= ai * mesh)
            factor = np.where(
                ok, np.minimum(factor, tab[np.minimum(dmin, len(tab) - 1)]), factor
            )
        return factor

    m = np.maximum(V, correction(np.zeros_like(r)))
    # Both slopes negative. If rho positive b<min(r,s) and all negative
    # edges <.4, the earlier mixed density is after averaging <= m.
    # For d>=.99 use y-tail instead.
    limit = up(exception * (k - 2) * I[-1], V)
    W = up(m[:, :, None] * J, V) + two[:, :, None]
    Wc = np.maximum.accumulate(W[::-1], axis=0)[::-1]

    KCOL = len(CUTOFF)
    out = np.zeros((KCOL, len(GI) + 1, STEPS + 1), np.int64)
    limits = np.zeros(KCOL, np.int64)
    floor = np.zeros((10, len(GI) + 1), np.int64)
    tier = np.array(
        [
            min(len(GI), max(0, up(40 * x.numerator, x.denominator) - GI[0]))
            for x in right
        ]
    )

    def enter(c, q, p):
        j = tier[q]
        if j == len(GI):
            limits[c] = max(limits[c], int(p[0]))
            return
        out[c, j] = np.maximum(out[c, j], p)

    anum = np.arange(2 * mesh + 1)
    lookup = np.minimum(mesh // 2, anum[None, :] * mesh // (mesh - r.T))
    # Nondecreasing ordering x<=y<=z
    for q in range(n):
        x, y = np.triu_indices(q + 1)
        fixed = T[lookup[q, (mag[x] + mag[y])], q]
        sums = (
            fixed
            + T[lookup[x, (mag[y] + mag[q])], x]
            + T[lookup[y, (mag[x] + mag[q])], y]
        )
        prior = sums.max(axis=0)

        enter(0, q, prior)
    reach = np.maximum.accumulate(W, axis=0)
    # both slopes negative with high r, smaller s, b in [lo,hi]
    for l, (lo, hi) in enumerate(itertools.pairwise(CUTOFF), 1):
        for q in range(n):
            if right[q] < lo:
                continue
            others = idx[(idx <= q) & (np.array(right) >= lo)]
            v = left[q]
            an = []
            al = []
            su = []
            for j in others:
                # slope interval for the smaller edge
                lower = (v - min(hi, right[j])) / (1 - left[j])
                upper = (right[q] - lo) / (1 - right[j]) if right[j] < 1 else F(1)
                upper2 = (right[j] - lo) / (1 - right[q]) if right[q] < 1 else F(1)
                an.append(max(0, min(mesh // 2, int(mesh * lower))))
                al.append(min(mesh // 2, int(mesh * upper)))
                su.append(min(mesh // 2, int(mesh * upper2)))
            # prefix and suffix may be combined
            sums = np.minimum(Wc[an, others], reach[al, others]) + reach[su, q]
            v = sums.max(axis=0)
            enter(l, q, v)

    def uncommon():
        fees = np.maximum(limit + two.max(axis=0), W[:, :, 0].max(axis=0))
        v = min(j for j, r0 in enumerate(left) if r0 >= F(13, 20))
        return int(fees.max()) + int(fees[v:].max())

    # d>=.99 forces max(r,s)>=.65. Both negative slopes, b <= s
    big = uncommon()
    limits[1:] = np.maximum(limits[1:], big)
    for tag, b in enumerate(CUTOFF[1:], 1):
        for t0, lower in enumerate((F(0),) + tuple(F(i, 40) for i in GI)):
            if lower <= b:
                floor[tag, t0] = BOUNDS[min(5, t0)]
    for tag in range(1, KCOL):
        lo, hi = CUTOFF[tag - 1 : tag + 1]
        minvar = np.array([int((1 - b) * V) for b in right])[None, :]
        minr = (
            np.array([int(max(s, lo) * V) for s in left])[None, :] + minvar * a // mesh
        )
        labels = np.minimum(6, np.array([int(s * 20) for s in left]))
        suffix = np.maximum.accumulate(pos[int(hi == 1), :, ::-1], axis=1)[:, ::-1]
        keys = np.array([int(v * V) for v in R], np.int64)
        # threshold minr maxr; small r may use support discount, others pay raw
        for tierid, (split, top) in enumerate(
            zip([0] + [i * 25000 for i in GI], [i * 25000 for i in GI] + [V])
        ):
            small = top < V
            ll = np.maximum(split, minr)
            lbound = np.minimum(4 * V, np.array([int((1 - z) * V) + 1 for z in left]))[
                None, :
            ]
            lower = np.where(a == mesh // 2, 0, split - up(lbound * (a + 1), mesh))
            beta = np.maximum(lower, int(lo * V))
            d0 = np.array([-ceil(-(2 / (1 + real(v))).sqrt(), V) for v in right])
            dmin = np.maximum((beta * d0[None]) * grid // (V * V), ll * grid // V)
            good = correction(dmin)
            label = np.searchsorted(keys, ll, side="right") - 1
            last = two + suffix[labels[None, :], label]
            valid = (
                np.array([s <= hi for s in left])[None, :]
                & (ll <= top)
                & (beta <= hi * V)
            )
            if not valid.any():
                continue
            if small:
                # d<=sqrt(2) *.4, no exceptional tail.
                costs = (
                    up(np.maximum(good, V)[valid, None] * J[valid], V)
                    + last[valid, None]
                )
                out[tag, tierid] = np.maximum(out[tag, tierid], costs.max(axis=0))
            else:
                prior = up(good * J[:, :, 0], V)
                regions = np.maximum(prior, limit[None]) + last
                value = int(regions[valid].max(initial=0))
                limits[tag] = max(limits[tag], value)
    floor[:4, -1] = np.maximum(floor[:4, -1], limits)

    # segment for 0-.1 has four rows, all others <=.4 have one row
    tag = 4
    for i in range(1, KCOL):
        for j in range(i, KCOL):
            for row, lo in enumerate(R):
                u = min(len(GI), max(0, 1 + int(40 * lo) - 4))
                floor[tag, u] = max(
                    floor[tag, u], highs[row] if j == KCOL - 1 else weak[row]
                )
            tag += 1
    return out[:, :-1], floor
