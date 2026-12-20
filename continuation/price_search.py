"""Optional proposal search for the aligned seven-test problem.

Pass a NEW output path. This code never updates the reference certificate.
It uses SciPy/HiGHS, then rechecks every proposal with the independent
integer and Arb verifiers. See seven.md, especially Sections 3 to 5.
"""

import json
import sys
from fractions import Fraction
from functools import lru_cache
from itertools import pairwise
from math import pi, sqrt
from pathlib import Path

import numpy as np
from flint import ctx
from scipy.optimize import linprog
from scipy.sparse import block_diag, csr_matrix, hstack, vstack
from scipy.special import ndtr, ndtri

from seven_finite import DEN, GRID, SCALE, truth_tables, verify
from seven_upper import Bank


def probabilities():
    m = GRID
    p = np.arange(1, 8) / 140
    x = ndtri(p)
    y = x[:, None]
    r = np.cos(np.pi * (np.arange(m) + 0.5) / m)[:, None, None]
    f = 0.5 * np.exp(-0.25 * (x + y) ** 2 / (1 + r) - 0.25 * (x - y) ** 2 / (1 - r)) / m
    z = np.minimum(p, p[:, None]) - np.pad(
        np.cumsum(f, axis=0), ((1, 0), (0, 0), (0, 0))
    )
    z = np.pad(z, ((0, 0), (1, 1), (1, 1)))
    z[:, 1:-1, -1] = p
    z[:, -1, 1:-1] = p
    z[:, -1, -1] = 1
    return np.diff(np.diff(z, axis=1), axis=2) * 140


class Search:
    def __init__(self):
        # Keep the mesh caches local to this instance and precision.
        self.delay = lru_cache(None)(self._delay)
        self.cot_cost = lru_cache(None)(self._cot_cost)
        scores = truth_tables()
        self.labels = list(scores)
        self.scores = {
            s: np.asarray([scores[key][s] for key in scores], dtype=np.int64)
            for s in scores[self.labels[0]]
        }
        i, j, k = np.asarray(self.labels).T
        self.locations = np.stack([8 * i + j, 64 + 8 * i + k, 128 + 8 * j + k])
        self.maps = csr_matrix(
            (np.ones(3 * 512), (np.tile(np.arange(512), 3), self.locations.ravel())),
            shape=(512, 192),
        )
        p = probabilities()
        self.prob = p.reshape(GRID + 1, 64)
        t = np.arange(GRID + 1) * pi / GRID
        self.r = np.cos(t)
        self.s = np.maximum(np.sin(t), 1e-30)
        self.cot = self.r / self.s
        self.zero = t * 0

        def mean(j):
            return p[:, 5:, :j].sum(axis=(1, 2)) / j

        d12 = mean(2) - mean(1)
        d13 = mean(3) - mean(1)
        self.charge = np.where(t < 0.15 * pi, 2 * d12 + d13, d12 + 0.2463 * self.cot)
        self.charge[GRID // 2 :] = 0
        self.joint = p[:, 5:, 1].sum(axis=1) / 2 + p[:, 5:, 2].sum(axis=1) / 3
        self.z = ndtri(np.arange(1, 8) / 140)

    def _delay(self, a, b):
        a, b = min(a, GRID // 2), min(b, GRID // 2)
        if min(a, b) == 0:
            return 0.4

        def combined(i):
            return ndtr((self.z[6] - self.r[a] * self.z[i - 1]) / self.s[a]) + ndtr(
                (self.z[4] - self.r[b] * self.z[i - 1]) / self.s[b]
            )

        d = 0.399 * (
            0.261 * self.cot[a] + max(0, (0.261 * self.r[b] - 0.099) / self.s[b])
        )
        return max(0, min(0.2, -1 / 6 + 11 / 30 * combined(2) + d / 3)) + max(
            0, min(0.2, -0.5 + 0.7 * combined(3))
        )

    def _cot_cost(self, units):
        return np.maximum(0, self.cot) * units / 100000

    def modes(self, box, case):
        (a, A), (b, B), (c, C) = box
        masks = [
            (1, self.charge, self.charge),
            (2, self.joint, self.zero),
            (3, self.zero, self.joint),
        ]
        if min(b, c) > 0 and max(B, C) <= GRID // 2:
            lower = self.r[A] - self.r[b] * self.r[c]
            upper = self.r[a] - self.r[B] * self.r[C]
            e = max(abs(lower), abs(upper)) / (self.s[b] * self.s[c])
            if e < 0.95:
                v = int(np.ceil((0.09388 / sqrt(1 - e * e) + 0.05845) * 1e5))
                masks.append((v, self.cot_cost(v), self.cot_cost(v)))
        if case == 0:
            fee = self.delay(a, b) + self.delay(a, c)
            choices = [(0, fee)]
            if fee:
                choices.append((1, 0))
        else:
            choices = [({2: 5, 3: 7}[case], 0)]
            if a >= GRID // 2:
                choices.append(({2: 9, 3: 10}[case], 0))
        return [
            (label, mode, x, y, fee) for label, fee in choices for mode, x, y in masks
        ]

    def propose(self, box, case):
        modes = self.modes(box, case)
        states = np.stack([self.scores[row[0]] for row in modes], axis=1)
        m = len(modes)
        reference = hstack([-self.maps, csr_matrix((512, 3)), csr_matrix(states / 420)])
        fees = np.asarray([row[4] for row in modes])
        costs = [np.zeros((m, GRID + 1))] + [
            np.stack([row[t] for row in modes]) for t in (2, 3)
        ]
        nodes = [np.arange(x, y + 1) for x, y in box]
        selected = [
            np.unique(
                np.r_[
                    v[:: max(32, len(v) // 35)],
                    v[-1],
                    v[(v == 3 * GRID // 20) | (v == 3 * GRID // 20 - 1)],
                ]
            )
            for v in nodes
        ]
        bounds = [
            ((-1.5, 1.5) if (i < 7 and j < 7) or (t == 0 and min(i, j) < 7) else (0, 0))
            for t in range(3)
            for i in range(8)
            for j in range(8)
        ]
        bounds.extend([(None, None)] * 3 + [(0, 1)] * m)
        for _ in range(25):
            secondary = hstack(
                [
                    block_diag([self.prob[v] for v in selected]),
                    block_diag([-np.ones((len(v), 1)) for v in selected]),
                    csr_matrix(np.vstack([a[:, v].T for a, v in zip(costs, selected)])),
                ]
            )
            mat = vstack([reference, secondary])
            sol = linprog(
                np.r_[np.zeros(192), np.ones(3), fees],
                A_ub=mat,
                b_ub=np.zeros(mat.shape[0]),
                A_eq=np.r_[np.zeros(195), np.ones(m)][None, :],
                b_eq=[1.0],
                bounds=bounds,
                method="highs",
                options={"dual_feasibility_tolerance": 1e-8},
            )
            if not sol.success or sol.fun >= 0.0163:
                return None
            tables = sol.x[:192].reshape(3, 64)
            w = sol.x[195:]
            vals = [
                self.prob[v] @ t + w @ u[:, v] for v, t, u in zip(nodes, tables, costs)
            ]
            total = w @ fees + sum(v.max() for v in vals)
            if total <= 0.01615 or total - sol.fun < 1e-6:
                break
            selected = [
                np.unique(np.r_[u, v[z.argmax()]])
                for u, v, z in zip(selected, nodes, vals)
            ]
        if total >= 0.0163:
            return None
        mult = np.rint(w * DEN).astype(np.int64)
        mult[w.argmax()] += DEN - mult.sum()
        tab = np.ceil(tables.ravel() * SCALE - 1e-6).astype(np.int64)
        need = states @ mult
        gap = need - tab[self.locations].sum(axis=0)
        for idx in np.flatnonzero(gap > 0):
            i, j, _ = self.labels[idx]
            tab[self.locations[0 if min(i, j) < 7 else 1, idx]] += gap[idx]
        assert min(mult) >= 0 and min(tab[self.locations].sum(axis=0) - need) >= 0
        return {
            "case": case,
            "box": box,
            "prices": tab.reshape(3, 8, 8).tolist(),
            "mix": [
                [int(row[0]), int(row[1]), int(v)] for row, v in zip(modes, mult) if v
            ],
        }

    def recurse(self, box, case, depth=0):
        if sum(x[0] for x in box) >= 2 * GRID or any(
            box[i][0] >= box[(i + 1) % 3][1] + box[(i + 2) % 3][1] for i in range(3)
        ):
            return
        row = self.propose(box, case)
        if row:
            yield row
            return
        if depth >= 20:
            raise RuntimeError((case, box))

        def priority(i):
            ell, r = box[i]
            return (
                (min(r, 42 * 128) - ell) * (1.15 if i == 0 else 1)
                if ell < 42 * 128
                else 0.3 * (r - ell)
            )

        i = max(range(3), key=priority)
        ell, r = box[i]
        assert r - ell > 1
        mid = (ell + r) // 2
        choices = [
            u * 128
            for u in (2, 5, 9, 10, 12, 15, 18, 20, 23, 25, 27, 30, 33, 36)
            if ell + (r - ell) * 0.25 <= u * 128 <= r - (r - ell) * 0.25
        ]
        if choices:
            mid = min(choices, key=lambda a: abs(a - mid))
        for sub in ((ell, mid), (mid, r)):
            yield from self.recurse(box[:i] + (sub,) + box[i + 1 :], case, depth + 1)

    def search(self):
        for case in (0, 2, 3):
            points = [0, 10, 20, 25, 30, 36, 60] if case == 0 else [0, 10, 20, 30, 60]
            for x in pairwise(points):
                for y in ((0, 15), (15, 20), (20, 30), (30, 60)):
                    z = (y[0], 60) if case in (0, 3) else (0, 60)
                    box = tuple((a * 128, b * 128) for a, b in (x, y, z))
                    yield from self.recurse(box, case)


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) != 2:
        raise SystemExit("Run without -O and supply a new JSON output path.")
    out = Path(sys.argv[1])
    if out.exists():
        raise SystemExit("Choose a new path. No files were modified.")
    rows = list(Search().search())
    verify(rows)
    ctx.prec = 160
    bank = Bank(True)
    peak = max(bank.evaluate(row) for row in rows)
    print("New certified upper in units of 1e-9", -((-peak * 10**9) // 1))
    assert peak < Fraction(164, 10000)
    with out.open("x", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps(rows, separators=(",", ":")) + "\n")
    print("PASS alternate proposal search", len(rows))
