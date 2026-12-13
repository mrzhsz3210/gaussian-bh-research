from itertools import combinations_with_replacement as CWR

import numpy as np
from scipy.special import ndtri


def case(K, n, q, half=True):
    cuts = np.arange(1, K + 1) * q / K
    d = np.unique(np.round(np.r_[0.0, cuts, 1 - cuts, 0.5 if half else [], 1.0], 14))
    mid = (d[:-1] + d[1:]) / 2
    D = len(mid)
    ix = np.array(list(CWR(range(D), n)), dtype=np.int32)
    b = np.searchsorted(cuts, mid) + 1

    def oracle(t):
        k = np.arange(1, n + 1)
        return np.max(np.where(t <= k + (K - n), k / np.maximum(t, k), 0.0), axis=1)

    pay = (oracle(b[ix]) + oracle(b[D - 1 - ix[:, ::-1]])) / 2
    return d, ix, pay


def rank1(K, q):
    return (
        q
        + max(2 * q - 1, 0)
        - max((1 + (K // 2) / K) * q - 1, 0)
        - max((2 - (K // 2) / K) * q - 1, 0)
    )


def grid(d, iv, N=2000, sub=4):
    D = len(d) - 1
    a = ndtri(d[1:-1])
    corr = np.cos(np.pi * np.arange(N + 1) / N)
    h = np.empty((N + 1, D + 1, D + 1))
    h[:, 0] = h[:, :, 0] = 0
    h[:, D] = h[:, :, D] = d[None, :]
    rho = np.cos((np.arange(N * sub) + 0.5) * np.pi / (N * sub))
    for i in range(D - 1):
        for j in range(i + 1):
            B, C = (a[i] + a[j]) ** 2 / 4, (a[i] - a[j]) ** 2 / 4
            g = np.exp(-B / (1 + rho) - C / (1 - rho)) / (2 * N * sub)
            seq = np.r_[
                min(d[i + 1], d[j + 1]),
                min(d[i + 1], d[j + 1]) - np.cumsum(g.reshape(N, sub).sum(axis=1)),
            ]
            h[:, i + 1, j + 1] = h[:, j + 1, i + 1] = seq
    h[0, 1:-1, 1:-1] = np.minimum.outer(d[1:-1], d[1:-1])
    h[-1, 1:-1, 1:-1] = np.maximum(np.add.outer(d[1:-1], d[1:-1]) - 1, 0)
    probs = np.diff(np.diff(h, 1, axis=1), 1, axis=2)
    pc = np.array([np.bincount(iv.ravel(), P.ravel(), minlength=iv.max() + 1) for P in probs])
    return corr, pc
