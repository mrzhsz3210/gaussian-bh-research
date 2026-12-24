"""The two satellite contributions, conditional on a common vertex."""

import numpy as np
from flint import arb

from last import R, S, ceil, real, tail

T = 2**20


def up(x, y=T):
    return -((-x) // y)


def mul(x, y):
    return x * y // T


def prod(x, y):
    return up(x * y)


def normal_table(M):
    a = np.array(
        [ceil(tail(-arb(i) / M), S) for i in range(-8 * M, 8 * M + 1)], np.int64
    )
    assert np.all(np.diff(a) >= 0)
    return np.r_[a, np.int64(S)]


class Check:
    def __init__(self, prices, fine):
        self.n, self.low, self.base, self.weights = prices
        self.grid = 512 if fine else 256
        self.end = 3 * T
        self.rows_allowed = len(R)
        self.cdf = normal_table(self.grid)
        self.rows = np.array([ceil(real((1 + r) / (1 - r)).sqrt(), T) for r in R])
        self.y = np.arange(self.weights.shape[1] - 1)
        self.prices = np.maximum.accumulate(
            np.column_stack((self.base, self.weights))[None, :, :]
            * (np.arange(len(R))[:, None, None] <= np.arange(len(R))[None, :, None]),
            axis=1,
        )
        assert self.rows[0] == T
        assert self.n <= 160 and self.weights.max() < 2 * S
        assert all(self.base + self.weights.sum(axis=1) < 2 * S)
        assert self.rows[-1] > 3 * T

    def phi(self, intercept, slope, u0, u1):
        # Phi at the top of the interval. The lower bound follows by
        # evaluating the reflected arguments and using normal symmetry.
        n = self.n
        v = up(np.maximum(164 * intercept, 335 * intercept), 100)
        w = (n * v + np.maximum(0, slope))[:, None] + slope[:, None] * self.y
        den = np.where(w >= 0, np.maximum(1, u0)[:, None], u1[:, None])
        # u=0 is a limiting face. Zero numerator is bounded by Phi(0);
        # strictly positive numerator with a vanishing divisor uses 1.
        k = up(w * self.grid, n * den)
        k = np.where((u0[:, None] == 0) & (w > 0), 8 * self.grid + 1, k)
        return self.cdf[np.clip(k + 8 * self.grid, 0, 16 * self.grid + 1)]

    def cost(self, boxes):
        c, b, u, C, B, U = boxes.T
        x = c + 2 * b
        X = (C + 2 * B).clip(max=self.end)
        assert np.all((x <= X) & (c <= C) & (b <= B) & (U > 0) & (u <= U))
        p = (x + T * T // x) // 2
        P = up(X + up(T * T, X), 2)
        q = (c + T * T // c) // 2
        Q = up(C + up(T * T, C), 2)
        g = (c - up(T * T, c)) // 2
        G = up(C - T * T // C, 2)
        # Reciprocal product decreases with c and x.
        v = (T + T**3 // (C * X)) // 2
        V = up(T + up(T**3, c * x), 2)
        e = mul(u, u)
        E = prod(U, U)
        f = T - E
        F = T - e
        h = T + e
        H = T + E
        a = mul(e, c) - prod(F, B)
        A = prod(E, C) - mul(f, b)
        t = mul(e, c) + mul(h, b)
        Z = prod(E, C) + prod(H, B)
        w = mul(b, v)
        W = prod(B, V)
        l = mul(e, g) - prod(F, W)
        L = prod(E, G) - mul(f, w)
        j = mul(e, g) + mul(h, w)
        J = prod(E, G) + prod(H, W)

        def fetch(k1, k2):
            i = np.searchsorted(self.rows, k1, side="right") - 1
            j = np.searchsorted(self.rows, k2, side="right") - 1
            return self.prices[
                np.minimum(i, self.rows_allowed - 1),
                np.minimum(j, self.rows_allowed - 1),
                :,
            ]

        xfee = fetch(x, X)
        cfee = fetch(c, C)

        def prob(price, a, A, m, M):
            lo = self.phi(-a, -m, u, U)
            hi = self.phi(A, M, u, U)
            hi[:, : self.low] = S
            mass = lo + hi - S
            assert (mass >= 0).all()
            weights = price[:, 1:]
            return (
                price[:, 0] * S
                + (weights[:, :-1] * mass).sum(axis=1)
                + weights[:, -1] * S
            )

        a1 = up(prod(H, Q), 4)
        a2 = up(prod(H, P), 4)
        satellite = prob(xfee, a, A, -up(prod(F, P), 2), a1 - mul(f, p) // 2) + prob(
            cfee, t, Z, -up(prod(F, Q), 2), a2 - mul(f, q) // 2
        )
        common = prob(xfee, a, A, l, L + a1) + prob(cfee, t, Z, j, J + a2)
        low, high = xfee[:, 1:], cfee[:, 1:]
        cap = (xfee[:, 0] + cfee[:, 0]) * S + np.maximum(
            low * (68 * S // 100) + high * (S // 2), low * S + high * (18 * S // 100)
        ).sum(axis=1)
        return satellite + np.minimum(common, cap)

    def run(self, goal, verbose=False):
        want = 2 * int(goal) * S
        boxes = np.array(
            [[T, 0, 0, self.end, (self.end - T) // 2 + 1, T]], dtype=np.int64
        )
        total = 0
        record = 0
        for level in range(55):
            out = []
            for i in range(0, len(boxes), 512):
                B = boxes[i : i + 512]
                fees = self.cost(B)
                total += len(B)
                good = fees <= want
                if np.any(good):
                    record = max(record, int(fees[good].max()))
                if not np.all(good):
                    out.append(B[~good])
            if not out:
                return total, up(record, 2 * S)
            pending = np.vstack(out)
            if verbose:
                print(level, len(pending), pending[0] / T, flush=True)
            axis = ([2, 2, 1, 2, 0, 1, 2, 1, 0] + [1, 2, 0] * 19)[level]
            mid = (pending[:, axis] + pending[:, axis + 3]) // 2
            assert np.all(mid > pending[:, axis])
            L = pending.copy()
            L[:, axis + 3] = mid
            pending[:, axis] = mid
            Rb = pending[pending[:, 0] + 2 * pending[:, 1] <= self.end]
            boxes = np.vstack([L, Rb])
        raise ValueError("depth")


# In units of 10**-6, in order of maximum negative magnitude.
BOUNDS = (1015000, 1090000, 1125000, 1135000, 1140000, 1150000)


def verify(prices, fine):
    from global_bound import density, quantile

    from last import HI, START, WIDTH, P

    t = quantile(P)
    assert t > arb(164) / 100 and quantile(P / HI) < arb(335) / 100
    assert START * 4 == 3 and WIDTH * 2 == 1
    assert (arb(335) / 164).log() * density(arb(1)) < arb(18) / 100
    c = Check(prices, fine)
    out = []
    for i, x in enumerate(BOUNDS):
        # A strict upper edge threshold. The last case covers 0<r<=.8.
        c.end = c.rows[i + 4] if i < 5 else 3 * T
        c.rows_allowed = i + 4 if i < 5 else len(R)
        assert i == 5 or 40 * R[i + 4] == i + 4
        out.append(c.run(x * 100))
    direct = c.base + c.weights.sum(axis=1)
    assert R[11] * 40 == 11 and R[-2] * 5 == 4
    assert direct[11:].max() + direct[-2:].max() <= BOUNDS[5] * 100
    return out
