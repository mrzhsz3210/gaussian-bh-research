"""K=4, one-sided Gaussian model. All estimated quantities are divided by q."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.special import ndtr, ndtri
from scipy.stats import qmc


def tail_sample(rows, q, cube, n):
    """Stratify by U_i <= q, then correct for multiple coverage by 1/N."""
    dim = rows.shape[1]
    z = ndtri(cube[:, :dim])
    z[:, 0] = ndtri(q * cube[:, 0])
    data = []
    for v in rows[:n]:
        # Reflect the first basis vector to +/- v, avoiding cancellation.
        u = v.copy()
        sign = 1 if v[0] >= 0 else -1
        u[0] += sign
        rotated = rows - np.outer(rows @ u, u) / (1 + abs(v[0]))
        rotated[:, 0] *= -sign
        data.append(z @ rotated.T)
    x = np.vstack(data)
    p = ndtr(x[:, :n]) / q
    weight = 1.0 / ((p <= 1).sum(axis=1) * len(cube))
    return np.sort(p, axis=1), x[:, -1], weight


def true_events(p):
    """p has the three sorted true p-values divided by q."""
    j = np.arange(1, 4)
    baseline = (p <= j / 4).any(axis=1)
    s = ((p <= (j + 1) / 4) * j).max(axis=1)
    return baseline, s


def optimize(y, w, b, s):
    """Maximize the empirical objective over three ordered cuts on latent Y."""
    order = np.argsort(y)
    y = y[order]
    s = s[order]
    gain = ((s / (s + 1) - b[order]) * w[order])
    ends = np.r_[0, np.flatnonzero(np.diff(y)) + 1, len(y)]
    pref = np.array([np.r_[0., np.cumsum(gain * (s == k))][ends]
                     for k in (1, 2, 3)])
    best1 = np.maximum.accumulate(pref[0])
    best2 = np.maximum.accumulate(best1 + pref[1])
    c = np.argmax(best2 + pref[2])
    d = np.argmax((best1 + pref[1])[:c+1])
    a = np.argmax(pref[0, :d+1])
    # Return cut probabilities, with exact constant decisions at 0 and 1.
    def cut(i):
        k = ends[i]
        if k == 0 or k == len(y):
            return float(k > 0)
        return float(ndtr((y[k-1] + y[k]) / 2))
    return np.dot(w, b) + best2[c] + pref[2, c], [cut(i) for i in (a, d, c)]


def evaluate(rows, q, cube, mixed, cuts=None):
    p, y, w = tail_sample(rows, q, cube, 3 if mixed else 4)
    if not mixed:
        return float(w @ (p <= np.arange(1, 5) / 4).any(axis=1)), None
    b, s = true_events(p)
    if cuts is None:
        return optimize(y, w, b, s)
    enabled = (s > 0) & (ndtr(y) <= np.asarray([0.] + cuts)[s])
    return float(w @ np.where(enabled, s / (1+s), b)), cuts


def unit(rows):
    return rows / np.linalg.norm(rows, axis=1, keepdims=True)


def designs(rng, count, mixed, q):
    dim = 3 if mixed else 4
    if mixed:
        yield np.array([[1.], [1.], [1.], [-1.]])
        yield np.array([[1.], [1.], [-1.], [-1.]])
        yield np.vstack((np.eye(3), [-1., 0., 0.]))
        for r in np.linspace(-.99, .99, 41):
            yield np.array([[1., 0.], [1., 0.], [r, np.sqrt(1-r*r)], [-1., 0.]])
    else:
        yield np.eye(4)
        yield np.array([[1.], [1.], [-1.], [-1.]])
        for r in (-1/3, -.25, -.15, -.05):
            t = np.sqrt(1-r)
            yield t * np.eye(4) + (np.sqrt(max(0., 1+3*r)) - t) / 4
        for r in np.linspace(-.99, -.01, 15):
            yield np.array([[1., 0.]] * 2 + [[r, np.sqrt(1-r*r)]] * 2)
    for i in range(count):
        d = int(rng.integers(2, dim + 1))
        v = rng.normal(size=(4, d))
        if i % 3 == 1:
            scale = 10 ** rng.uniform(-2, .4) / abs(ndtri(q / 4))
            signs = rng.choice([-1., 1.], 4)
            if mixed and rng.random() < .6:
                signs = np.array([1., 1., 1., -1.])
            v = v * scale
            v[:, 0] += signs
        elif i % 3 == 2:
            v[1] = v[0] + rng.normal(size=d) * 10 ** rng.uniform(-3, 0)
            if mixed:
                v[3] = -v[0] + rng.normal(size=d) * 10 ** rng.uniform(-3, 0)
        yield unit(v)


def sobol(m, seed):
    return np.clip(qmc.Sobol(4, scramble=True, seed=seed).random_base2(m),
                   1.e-15, 1-1.e-15)


def run(q, mixed, args, seed):
    rng = np.random.default_rng(seed)
    cube = sobol(args.m, seed)
    pool = []
    for rows in designs(rng, args.count, mixed, q):
        val, cuts = evaluate(rows, q, cube, mixed)
        pool.append((float(val), rows, cuts))
    # Refine one contender per latent dimension, retaining singular faces.
    shortlist = []
    for d in sorted({x[1].shape[1] for x in pool}):
        best = max((x for x in pool if x[1].shape[1] == d), key=lambda x: x[0])
        if d > 1:
            for scale in np.geomspace(.15, .0005, args.refine):
                rows = unit(best[1] + scale*rng.normal(size=(4, d)))
                val, cuts = evaluate(rows, q, cube, mixed)
                candidate = (float(val), rows, cuts)
                pool.append(candidate)
                if val > best[0]:
                    best = candidate
        shortlist.append(best)
    out = []
    for val, rows, cuts in shortlist:
        check = [evaluate(rows, q, sobol(args.check, seed + 100 + i), mixed, cuts)[0]
                 for i in range(args.reps)]
        out.append(dict(train=val, rows=rows.tolist(), sigma=(rows @ rows.T).tolist(),
                        cuts=cuts, check_ratios=check, mean=float(np.mean(check)),
                        se=float(np.std(check, ddof=1)/np.sqrt(len(check)))))
    return dict(q=q, mode="mixed" if mixed else "global", seed=seed, tried=len(pool),
                shortlist=out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--q", type=float, nargs="+",
                        default=[1e-8, .001, .01, .025, .05, .1, .15, .2, .25, .3, .35, .4,
                                 .45, .5, .52, .54, .55, .56, 4/7, .6, .65, 2/3])
    parser.add_argument("--count", type=int, default=512)
    parser.add_argument("--refine", type=int, default=96)
    parser.add_argument("--m", type=int, default=10)
    parser.add_argument("--check", type=int, default=15)
    parser.add_argument("--reps", type=int, default=6)
    parser.add_argument("--seed", type=int, default=19589)
    parser.add_argument("--out", default="results/search.json")
    args = parser.parse_args()
    records = []
    for j, level in enumerate(args.q):
        for mixed in (True, False):
            rec = run(level, mixed, args, args.seed + 1000*(2*j+int(mixed)))
            records.append(rec)
            print(level, rec["mode"], max(x["mean"] for x in rec["shortlist"]), flush=True)
    Path(args.out).write_text(json.dumps(dict(settings=vars(args), results=records),
                                         indent=2, allow_nan=False), encoding="utf8")
