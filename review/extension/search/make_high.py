import json
import sys
import time
from fractions import Fraction as F
from pathlib import Path

import numpy as np

from graphlp import orbit_lp

S = 10**6
M = 10**6
ROOT = Path(__file__).resolve().parent
goals = {
    (5, 3): F(".545"),
    (5, 4): F(".615"),
    (6, 3): F(".515"),
    (6, 4): F(".60"),
    (6, 5): F(".645"),
    (7, 4): F(".565"),
    (7, 5): F(".640"),
    (7, 6): F(".696"),
}


def cut(k):
    return F(k, k + k // 2)


def lower(k, t):
    return min(1, 3 * t - 1, t * (k + k // 2) / k)


def inv(k, x):
    return max((x + 1) / 3, x * k / (k + k // 2))


def candidate(k, n, q):
    rho = np.cos(np.pi / 8)
    cases = [(-1, 1, n, "all")] if n < k - 1 else [(-1, rho, n, "far"), (rho, 1, 2, "pair")]
    out = {}
    best = 0.0
    for a, b, d, tag in cases:
        t, T, W = orbit_lp(
            k, n, float(q), a, b, N=512 if n < 6 else 768, lim=2, dist=d, res=True, reg=5e-9
        )
        best = max(best, t)
        mats = [w - w.mean() for w in W]
        mats[-1] += sum(w.mean() for w in W)
        out[tag] = [(np.ceil(w * S - 1e-7).astype(int) + 1).tolist() for w in mats]
    return best, out


def generate(k, n):
    t0 = time.time()
    l = goals[k, n]
    r = cut(k)
    records = []
    for idx in range(100):
        t, w = candidate(k, n, r)
        gap = lower(k, float(r)) - t
        if gap < 0.00014:
            raise ValueError((k, n, r, t, gap))
        tol = min(0.002, max(0.00014, 0.18 * gap))
        x = max(l, F(int(np.ceil(inv(k, t + tol) * M)), M))
        if x - l < F(5, 10000) and float(lower(k, l)) > t + 0.00016:
            x = l
        assert x < r
        print(
            k,
            n,
            idx + 1,
            str(x),
            str(r),
            round(t, 8),
            round(float(lower(k, x)) - t, 7),
            round(time.time() - t0, 2),
            flush=True,
        )
        records.append(dict(k=k, n=n, left=str(x), right=str(r), scale=S, w=w))
        if x == l:
            break
        r = x
    assert x == l
    (ROOT / ("hi-%s-%s.json" % (k, n))).write_text(
        json.dumps(records[::-1], separators=(",", ":")), encoding="utf-8"
    )


if __name__ == "__main__":
    for k, n in goals:
        if len(sys.argv) < 2 or int(sys.argv[1]) == k:
            generate(k, n)
