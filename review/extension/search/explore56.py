"""Exploratory only. Conditional scrambled Sobol samples, block directions and
coordinatewise monotone gate fits. The estimates in this script prove no inequality.
Run with NumPy and SciPy, with OPENBLAS_NUM_THREADS=1.
"""

import numpy as np
from scipy.special import ndtri
from scipy.stats import qmc


def points(dim, m, seed):
    return qmc.Sobol(dim, scramble=True, seed=seed).random_base2(m)


def data(B, n, unif, q):
    # Condition separately on each true p<=q. Divide every sample by the number
    # of eligible strata. Return the estimator for FDR/q.
    k, d = B.shape
    G = ndtri(unif)
    G[:, 0] = ndtri(unif[:, 0] * q)
    views = []
    for v in B[:n]:
        p = v.copy()
        p[0] += 1 if v[0] >= 0 else -1
        sign = 1 if v[0] < 0 else -1
        Q = np.eye(d) - 2 * np.outer(p, p) / (p @ p)
        Q[:, 0] *= sign
        views.append(G @ (B @ Q).T)
    latent = np.vstack(views)
    true = np.searchsorted(ndtri(np.arange(1, k + 1) * q / k), latent[:, :n]) + 1
    w = (1 / len(G)) / np.maximum(1, (true <= k).sum(1))
    return latent[:, n:], true, w


def score(bins, n):
    k = bins.shape[1]
    r = np.arange(1, k + 1)
    mask = np.sort(bins, axis=1) <= r
    counts = np.max(mask * r, axis=1)
    return (bins[:, :n] <= counts[:, None]).sum(axis=1) / np.maximum(1, counts), counts


def fit(U, T, w, initial):
    k = initial.shape[1]
    m = U.shape[1]
    n = T.shape[1]
    cuts = initial.copy()

    def state(i):
        return np.searchsorted(cuts[i], U[:, i], side="left") + 1

    allb = np.column_stack([T] + [state(i) for i in range(m)])
    pool = []
    for a in range(m):
        order = np.argsort(U[:, a], kind="stable")
        y = U[order, a]
        pool.append((order, np.r_[0, np.flatnonzero(np.diff(y)) + 1, len(y)], y))
    for iteration in range(4):
        changed = False
        for a in range(m):
            order, p, y = pool[a]
            allb[:, n + a] = k + 1
            f0, _ = score(allb, n)
            allb[:, n + a] = 1
            f1, r = score(allb, n)
            r = r[order]
            delta = ((f1 - f0) * w)[order]
            prev = np.zeros(len(p))
            links = []
            for j in range(2, k + 1):
                vals = prev + np.r_[0, np.cumsum(delta * (r == j))][p]
                ids = np.maximum.accumulate(vals)
                links.append(np.maximum.accumulate(np.where(vals == ids, np.arange(len(p)), 0)))
                prev = ids
            t = len(p) - 1
            out = [-np.inf] * k
            for idx in range(k - 2, -1, -1):
                t = links[idx][t]
                h = p[t]
                out[idx + 1] = (
                    np.inf if h == len(y) else (-np.inf if h == 0 else (y[h - 1] + y[h]) / 2)
                )
            if not np.array_equal(cuts[a], out):
                changed = True
            cuts[a] = out
            allb[:, n + a] = state(a)
        if not changed:
            break
    return w @ score(allb, n)[0], cuts


def unit(v):
    return v / np.linalg.norm(v, axis=1)[:, None]


def generate(k, n, q, rng):
    m = k - n
    # Exactly tied, perturbed, and separated directions.
    for size in range(n // 2 + 1):
        for rho in [-1, -0.55, 0, 0.45, 0.9] if size else [0]:
            B = np.eye(2)
            B[1] = [rho, np.sqrt(max(0, 1 - rho * rho))]
            truth = [B[0]] * (n - size) + [B[1]] * size
            A = [-B[i % 2] for i in range(m)]
            c = np.full((m, k), -np.inf)
            for i in range(m):
                a = n - size if i % 2 == 0 else size
                if a:
                    c[i, a + m - 1 :] = -ndtri(a * q / k)
            yield np.array(truth + A), c
    for it in range(200):
        d = int(rng.integers(2, n + 1))
        if it % 4 == 0:
            truth = unit(rng.normal(size=(n, d)))
        elif it % 4 == 1:
            axis = unit(rng.normal(size=(1, d)))
            truth = unit(axis + 10 ** rng.uniform(-3, 0) * rng.normal(size=(n, d)))
        elif it % 4 == 2:
            b = unit(rng.normal(size=(2, d)))
            truth = unit(
                b[np.arange(n) % 2] + 10 ** rng.uniform(-4, -0.1) * rng.normal(size=(n, d))
            )
        else:
            truth = unit(rng.normal(size=(n, d)))
            truth[:2] = truth[0]
        alt = -truth[rng.choice(n, m, replace=False)]
        if it % 3:
            alt = unit(alt + rng.normal(size=(m, d)) * 10 ** rng.uniform(-3, 0.5))
        c = np.full((m, k), -np.inf)
        for i in range(m):
            c[i, int(rng.integers(1, k)) :] = -ndtri(rng.uniform(0.3, 4) * q / k)
        yield np.vstack((truth, alt)), c


def run(k, n, q):
    seed = 100000 * k + n * 10 + int(1e7 * q)
    rng = np.random.default_rng(seed)
    groups = {d: points(d, 10, seed + d) for d in range(2, n + 1)}
    best = (-1, None, None)
    total = 0
    for B, c in generate(k, n, q, rng):
        U, T, w = data(B, n, groups[B.shape[1]], q)
        val, t = fit(U, T, w, c)
        if val > best[0]:
            best = (val, B, t)
        total += 1
    val, B, c = best
    estimates = []
    for j in range(6):
        U, T, w = data(B, n, points(B.shape[1], 15, seed + 250 + j), q)
        full = np.column_stack(
            [T] + [np.searchsorted(c[i], U[:, i], side="left") + 1 for i in range(k - n)]
        )
        estimates.append(w @ score(full, n)[0])
    print(
        "search only",
        k,
        n,
        q,
        "candidates",
        total,
        "training",
        round(val, 7),
        "hold-out FDR/q",
        round(float(np.mean(estimates)), 7),
        "SD",
        round(float(np.std(estimates, ddof=1)), 7),
        flush=True,
    )


if __name__ == "__main__":
    import sys

    for k in [int(sys.argv[1])] if len(sys.argv) > 1 else [5, 6]:
        for n in range(3, k):
            for q in (1e-7, 0.05, 0.3, 0.5):
                run(k, n, q)
