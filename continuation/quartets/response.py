"""Localized bounds on the mean of the symmetric density ratio."""

from fractions import Fraction as F

import numpy as np
from flint import arb
from global_bound import ceil, quantile

from support import HI, V, fpanels

Z = 10**6
E = 10**8
B = 10**9


def up(v, d):
    return -((-v) // d)


def gauss(size):
    return np.asarray(
        [ceil((-((arb(i) / size) ** 2) / 2).exp(), E) for i in range(8 * size + 1)],
        np.int64,
    )


def compute(fine, levels, mesh, verbose=False):
    n, grid, size = (400, 32, 4000) if fine else (240, 25, 2500)
    assert Z % grid == 0 and mesh % 100 == 0
    nU = 4 * grid + 1
    delta = Z // grid
    t = quantile(F(1, 20))
    _mass, panels, _last = fpanels(HI, t, 5, n)
    rem = (HI - 1) * (-5 * t - arb(25) / 4).exp() / (t + arb(5) / 2)
    nrows = 99 * mesh // 100
    normal = gauss(size)
    base = np.arange(nU) * delta
    tt = -ceil(-t, Z)
    y = np.arange(1, n + 1)
    index = np.arange(nU)
    out = []
    for ri, ai in levels:
        r = arb(ri) / 100
        a = arb(ai) / 100
        z0 = t * (1 + a)

        def factor(y, r=r, a=a, z0=z0):
            return (
                -r / (1 - r) * t * y
                - r * r * y * y / (2 * (1 - r * r))
                - a * z0 * y / 2
            ).exp()

        den0 = sum(p * factor(y) for y, p in panels)
        weights = [
            (p * factor(y - arb(5) / n) / den0, y / (2 * (1 + r)).sqrt())
            for y, p in panels
        ]
        w = np.array([ceil(v, Z) for p, v in weights], np.int64)
        k = np.array([ceil(p * (v * v / 2).exp(), B) for p, v in weights], np.int64)
        h = np.array([ceil(p, B) for p, v in weights], np.int64)
        assert sum(k) < 4 * B and np.all(w < 4 * Z)
        v0 = -ceil(-(z0 * z0 - z0 ** (-2)).sqrt(), Z)
        tab = []
        for i in range(nrows):
            d = arb(i) / mesh
            b = arb(i + 1) / mesh
            sd = (1 - d * d).sqrt()
            lo = (1 - b * b).sqrt()
            s = ceil(sd, Z)
            u = base - ceil(-d * z0, Z)
            end = u + delta
            # At a given unshifted point d(1+a)T in [u,u+delta],
            # the shift d*a*y/2 does not exceed (u+delta-d_left*t)*y/(2t).
            j = (
                1
                + index[None, :]
                + up(
                    (end + ceil(-d * t, Z))[None, :] * 5 * y[:, None],
                    2 * tt * delta * n,
                )
            )
            j[:, -1] = nU - 1
            j = j.clip(max=nU - 1)
            g1 = np.maximum(0, np.abs(w[:, None] - u[None, :]) - 1)
            g2 = (w - 1)[:, None] + u[None, :]
            G = (
                normal[np.minimum(8 * size, g1 * size // s)]
                + normal[np.minimum(8 * size, g2 * size // s)]
            )
            # interpolation at links spaced delta using second derivative >= -1/sd^2
            err = ceil(1 / (8 * grid * grid * sd**2), 2 * E)
            upper = np.minimum(
                np.maximum.accumulate(G[:, ::-1], axis=1)[:, ::-1],
                np.take_along_axis(np.maximum.accumulate(G, axis=1), j, axis=1),
            )
            mx = np.where(
                (w[:, None] <= s) | (u[None, :] >= w[:, None]), G, upper + err
            )
            ok = w * (i + 1) <= v0 * mesh
            missing = int((h[~ok] + k[~ok]).sum()) * E
            ans = int(((k * ok) @ mx).max()) + missing
            tab.append(ceil((arb(ans) / (2 * B * E) + rem / den0) / lo, V))
        if verbose:
            print(
                "response",
                ri,
                ai,
                "upper",
                *[
                    max(tab[i * mesh // 100 :])
                    for i in (0, 15, 25, 35, 42, 50, 60, 70, 80, 90)
                ],
                flush=True,
            )
        out.append(np.maximum.accumulate(tab[::-1])[::-1])
    return np.asarray(out, np.int64)
