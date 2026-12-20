"""Continuous upper certificate for two double nulls and a singleton.
Enumerate the rank inequalities, then bound the three angle functions.
All grid scores are Python integers. The analytic proof is in seven.md.
"""

import sys
from fractions import Fraction as F
from functools import lru_cache
from itertools import pairwise

from flint import arb, ctx

from seven_finite import DEN, GRID, SCALE, read, verify


def real(v):
    return arb(v.numerator) / v.denominator


def ceil(v):
    return int(v.upper().ceil().unique_fmpz())


def cdf(v):
    return (-v / arb(2).sqrt()).erfc() / 2


def diffs(table):
    def x(i, j):
        return table[i][j] if i < 8 and j < 8 else 0

    out = {}
    for i in range(8):
        for j in range(8):
            a = x(i, j) - x(i + 1, j) - x(i, j + 1) + x(i + 1, j + 1)
            key = tuple(sorted((i + 1, j + 1)))
            out[key] = out.get(key, 0) + a
    return {k: v for k, v in out.items() if v}


class Bank:
    def __init__(self, fine):
        # Keep the mesh caches local to this instance and precision.
        self.rectangle = lru_cache(None)(self._rectangle)
        self.m = GRID * (8 if fine else 4)
        self.p = 2**31
        self.unit = self.m * self.p
        self.error = F(13 * 5000, 8 * self.m**2) + F(1, self.p)
        self.z = {i: arb(2).sqrt() * (arb(i) / 70).erfcinv() for i in range(1, 8)}
        z = self.z
        assert z[1] - z[2] < real(F(261, 1000)) and z[4] - z[5] > real(F(99, 1000))
        inv = 1 / (2 * arb.pi()).sqrt()
        assert inv < real(F(399, 1000))

        def lam(i):
            return inv * (-(z[i] ** 2) / 2).exp() * 140 / i

        self.d = (lam(1) - lam(2)) * inv
        self.e = (lam(2) - lam(3)) * inv
        assert self.d > 0 and self.e > 0 and 2 * self.d + self.e < real(F(2463, 10000))
        assert (arb(3) / 20).cos_pi() * z[3] > z[5]
        self.cot = {}
        # Upper-rounded cot(pi t) on required mesh nodes only.
        for k in range(1, self.m // 2):
            arg = arb(k) / self.m
            self.cot[k] = ceil(arg.cos_pi() / arg.sin_pi() * self.unit)
        self.cot[self.m // 2] = 0
        cosines = [(arb(2 * i + 1) / (2 * self.m)).cos_pi() for i in range(self.m)]
        self.inv = [(1 / (1 + c), 1 / (1 - c)) for c in cosines]
        print(
            "Arb bits",
            ctx.prec,
            "panels",
            self.m,
            "error per rectangle <=",
            float(self.error),
        )

    def _rectangle(self, i, j):
        if j == 8:
            return [(i if i < 8 else 140) * self.unit] * (self.m + 1)
        a = (self.z[i] + self.z[j]) ** 2 / 4
        b = (self.z[i] - self.z[j]) ** 2 / 4 if i != j else arb(0)
        u = arb(3) / 2
        bound = 70 * arb.pi() * arb(2).sqrt() * u * u.sqrt() * (-u).exp()
        assert bound * (1 / a.sqrt() + (1 / b.sqrt() if i != j else 0)) < 5000
        values = [i * self.unit]
        for s, t in self.inv:
            v = (70 * self.p) * (-a * s - b * t).exp()
            rounded = round(float(v))
            assert abs(v - rounded) < 1
            values.append(values[-1] - rounded)
        assert abs(F(values[-1], self.unit)) < self.error
        assert abs(F(values[self.m // 2], self.unit) - F(i * j, 140)) < self.error
        return values

    def scan(self, coeff, left, right, cot):
        terms = [(v, self.rectangle(i, j)) for (i, j), v in coeff.items() if v]
        tv = sum(abs(v) for (i, j), v in coeff.items() if j < 8)
        lo, hi = left * (self.m // GRID), right * (self.m // GRID)
        assert 0 <= lo < hi <= self.m and cot >= 0
        if cot:
            assert 0 < lo < hi <= self.m // 2
        # The extra factor 100000 makes the cotangent term integral.
        peak = None
        for k in range(lo, hi + 1):
            v = sum(c * row[k] for c, row in terms) * 100000
            if cot:
                v += cot * self.cot[k]
            if peak is None or v > peak:
                peak = v
        return F(peak, 100000 * self.unit * SCALE) + self.error * tv / SCALE

    @staticmethod
    def cos(i):
        if i == GRID // 2:
            return arb(0)
        return (arb(i) / GRID).cos_pi()

    def conditional(self, box, mode):
        (a, A), (b, B), (c, C) = box
        assert 0 < b < B <= GRID // 2 and 0 < c < C <= GRID // 2
        lo = self.cos(A) - self.cos(b) * self.cos(c)
        hi = self.cos(a) - self.cos(B) * self.cos(C)
        base = (arb(b) / GRID).sin_pi() * (arb(c) / GRID).sin_pi()
        r = abs(lo).max(abs(hi)) / base
        assert r < 1 and self.d / (1 - r * r).sqrt() + self.e < real(F(mode, 100000))

    def endpoint_charge(self, a, b):
        # Delay costs for one pair. Nonpositive correlations use zero.
        a, b = min(a, GRID // 2), min(b, GRID // 2)
        if a == 0 or b == 0:
            return F(2, 5)
        x, y = self.cos(a), self.cos(b)
        s = (arb(a) / GRID).sin_pi()
        t = (arb(b) / GRID).sin_pi()

        def loss(i):
            return cdf((x * self.z[i] - self.z[7]) / s) + cdf(
                (y * self.z[i] - self.z[5]) / t
            )

        d = real(F(399, 1000)) * (
            real(F(261, 1000)) * x / s + ((261 * y - 99) / 1000).max(arb(0)) / t
        )
        first = -real(F(1, 6)) + real(F(11, 30)) * loss(2) + d / 3
        second = -real(F(1, 2)) + real(F(7, 10)) * loss(3)

        def cap(v):
            return min(F(1, 5), max(F(0), F(ceil(10**10 * v), 10**10)))

        return cap(first) + cap(second)

    def price(self, rec, edge):
        a, b = rec["box"][edge]
        base = diffs(rec["prices"][edge])
        if not edge:
            return self.scan(base, a, b, 0)
        cuts = sorted({a, b} | {u for u in (3 * GRID // 20, GRID // 2) if a < u < b})
        values = []
        for ell, r in pairwise(cuts):
            coeff = dict(base)
            cot = constant = 0

            def charge(x, y, z, coeff=coeff):
                for i, v in enumerate((x, y, z), 1):
                    key = (i, 5)
                    coeff[key] = coeff.get(key, 0) + v

            for label, mode, w in rec["mix"]:
                c = 420 * w
                if mode == 1:
                    if r <= 3 * GRID // 20:
                        charge(3 * c, -c, -c // 3)
                    elif r <= GRID // 2:
                        charge(c, -c // 2, 0)
                        cot += 24630 * c
                elif mode in (2, 3):
                    if mode == edge + 1:
                        charge(c // 2, -c // 6, -c // 3)
                        constant += 5 * c // 6
                else:
                    assert mode >= 10000
                    cot += mode * c
            values.append(self.scan(coeff, ell, r, cot) + F(constant, SCALE))
        return max(values)

    def evaluate(self, rec):
        (a, _), (b, _), (c, _) = rec["box"]
        for label, mode, w in rec["mix"]:
            if mode >= 10000:
                self.conditional(rec["box"], mode)
        cost = sum(w for label, mode, w in rec["mix"] if label == 0)
        delay = (self.endpoint_charge(a, b) + self.endpoint_charge(a, c)) * F(cost, DEN)
        return sum(self.price(rec, e) for e in range(3)) + delay


def check(fine):
    ctx.prec = 160 if fine else 100
    records = read()
    verify(records)
    bank = Bank(fine)
    best = {}
    for row, rec in enumerate(records, 1):
        val = bank.evaluate(rec)
        key = rec["case"]
        best[key] = max(best.get(key, (F(-100), 0)), (val, row))
        if val >= F(164, 10000):
            print("CHECK", row, float(val), rec["box"], rec["mix"])
    for k, (v, j) in sorted(best.items()):
        print("case", k, "row", j, "upper in units 1e-9", -((-v * 10**9) // 1))
    assert max(best.values())[0] < F(164, 10000)
    print("PASS upper for all aligned nonincreasing signal functions")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--fine"]):
        raise SystemExit("Use assertions and either --fine or no arguments.")
    check(bool(sys.argv[1:]))
