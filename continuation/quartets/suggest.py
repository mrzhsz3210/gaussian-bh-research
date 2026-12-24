"""Optional certificate search. Only the integer factors are used in verification."""

import clarabel as cl
import numpy as np
from scipy import sparse

from graphs import cases, check, forms, stamp, tops
from prior import STEPS
from support import V


def solve(k, proj, cost, verbose=False):
    price, lo = cost
    P = (1.0 - proj[[0, 1, 1, 1]] / V) * (k - 3) / (k - 2)
    gs, A = cases()
    sizes = [g / 24 / (k - (1 if i == 0 else 2)) for i, g in enumerate(forms(k, gs))]
    m = len(gs)

    z = 0

    def ids(*shape):
        nonlocal z
        n = np.prod(shape)
        arr = np.arange(z, z + n).reshape(*shape)
        z += n
        return arr

    obj = ids(1)[0]
    th = ids(4, 13)
    lam = ids(4, 13)
    costid = ids(4, 20, 13)
    prefix = ids(4, 20, 14)
    bound = ids(m)
    offset = z
    cols = []
    cones = []
    for f in sizes:
        idx = np.tril_indices(f.shape[1])
        fac = np.where(idx[0] == idx[1], 1.0, 2.0**0.5)
        cols.append(f[:, idx[0], idx[1]] * fac)
        cones.append(cl.PSDTriangleConeT(f.shape[1]))
    tailwidth = sum(v.shape[1] for v in cols)
    form = sparse.hstack(
        [
            sparse.csr_matrix(-np.ones((m, 1))),
            sparse.csr_matrix((m, offset - m - 1)),
            sparse.eye(m),
            sparse.csr_matrix(np.hstack(cols)),
        ]
    )
    floor = np.zeros((20, 14))
    floor[:10] = lo / V
    old = np.maximum.accumulate(floor, axis=1)

    def items():
        for g in range(m):
            yield [bound[g]], [-1.0], 0.0
        for i in range(4):
            for j, row in enumerate(price[i]):
                yield [lam[i, j]], [-1.0], 0.0
                for t, price0 in enumerate(row):
                    yield (
                        [th[i, j], lam[i, j]],
                        [-1.0, min(t + 1, STEPS) / STEPS],
                        -price0 / V,
                    )
                for a in range(20):
                    x = costid[i, a, j]
                    y = prefix[i, a, j]
                    yield [x], [-1.0], -floor[i, j]
                    yield [th[i, j], lam[i, j], x], [1.0, -P[i, j, a], -1.0], 0.0
                    yield [x, y], [1.0, -1.0], 0.0
                    if j:
                        yield [prefix[i, a, j - 1], y], [1.0, -1.0], 0.0
            for a in range(20):
                yield [prefix[i, a, 13]], [-1.0], -floor[i, 13]
                yield [prefix[i, a, 12], prefix[i, a, 13]], [1.0, -1.0], 0.0
        for g, row in tops():
            for j in range(14):
                indices = []
                bb = 0.0
                for ti, (i, a) in enumerate(row):
                    if j < 13 and i < 4:
                        indices.append((costid if ti < 2 else prefix)[i, a, j])
                    elif j == 13 and i < 4 and ti >= 2:
                        indices.append(prefix[i, a, 13])
                    else:
                        bb += (floor if ti < 2 else old)[i, j]
                yield [bound[g], *indices], [-1.0] + [0.25] * len(indices), -0.25 * bb

    indices = []
    jndices = []
    vals = []
    b = []
    for rid, (ij, x, bb) in enumerate(items()):
        indices.extend([rid] * len(ij))
        jndices.extend(ij)
        vals.extend(x)
        b.append(bb)
    nonneg = sparse.csr_matrix(
        (vals, (indices, jndices)), shape=(len(b), form.shape[1])
    )
    constraints = sparse.vstack(
        (
            form,
            nonneg,
            sparse.hstack(
                (sparse.csr_matrix((tailwidth, offset)), -sparse.eye(tailwidth))
            ),
        )
    ).tocsc()
    num = constraints.shape[1]
    cones = [cl.NonnegativeConeT(m + len(b)), *cones]
    settings = cl.DefaultSettings()
    settings.verbose = False
    settings.max_threads = 1
    varP = sparse.csc_matrix((num, num))
    c = np.zeros(num)
    c[obj] = 1.0
    Bvec = np.r_[np.zeros(m), b, np.zeros(tailwidth)]
    solver = cl.DefaultSolver(varP, c, constraints, Bvec, cones, settings)
    sol = solver.solve()
    x = np.array(sol.x)
    y = np.array(sol.z[:m])
    print(
        "LP",
        k,
        sol.status,
        x[0],
        1 + x[0] * (k - 1) / 300,
        "sec",
        round(sol.solve_time, 2),
    )
    if verbose:
        print("mean", np.round(y @ A.sum(axis=2) / 4, 3))
    mat = []
    for G in sizes:
        n = G.shape[1]
        tmp = np.zeros((n, n))
        ix = np.tril_indices(n)
        nn = len(ix[0])
        tmp[ix] = x[offset : offset + nn] * np.where(
            ix[0] == ix[1], 0.5, 1 / np.sqrt(2)
        )
        offset += nn
        mat.append(tmp + tmp.T)
    cert = stamp((x[0], x[lam], mat))
    h = check(k, proj, cost, cert, verbose)
    print("check", h / 4.0e6, 1 + h * (k - 1) / 1.2e9)
    return cert
