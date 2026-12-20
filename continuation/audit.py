"""Second calculations for three steps in the continuation.

Compare the pair integral in the residual displacement variable with
integration in the correlation parameter. Evaluate the seven-null witness
by real Hermite projection on the no-rejection event. Check finite cases
of the deterministic counting arguments. See audit.md for scope.
"""

import sys
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement

from flint import acb, arb, arb_series, ctx

from global_bound import best, optimum, quantile, real


def direct_weight(k, j, p):
    x, z = quantile(p * j / k), quantile(p / k)
    r = optimum(k, j, p)
    sigma = (1 - r**2).sqrt()
    c = (1 + r) * x / sigma
    b = r / sigma
    split = z - x
    T = arb(12)
    assert b > 0 and 0 < split < T
    norm = b / (2 * arb.pi()).sqrt()
    inv2 = 1 / arb(2).sqrt()

    def integrand(y, left):
        v = ((x + y) * inv2).erfc() / (2 * real(p * j / k))
        return (
            norm * (-((c + b * y) ** 2) / 2).exp() * ((1 - v) if left else (j - 1) * v)
        )

    a1 = acb.integral(lambda y, _: integrand(y, True), 0, split)
    a2 = acb.integral(lambda y, _: integrand(y, False), split, T)
    # On the tail, f_j=(j-1)v. Integrate the density factor
    # over all y and bound v by its value at 12.
    error = (j - 1) * ((x + T) * inv2).erfc() / (2 * real(p * j / k))
    assert error < arb("1e-34") and (a1 + a2).imag.contains(0)
    val = (a1 + a2).real + arb(0, error.upper())
    return val


def weights(fine):
    ctx.prec = 168 if fine else 112
    p = F(1, 20)
    count = 0
    for k in range(8, 32):
        for j in range(2, k + 1) if fine else {2, k // 2, k - 1, k}:
            val = direct_weight(k, j, p)
            reference = best(k, j, p, ctx.prec)
            assert val.overlaps(reference) and val.rad() < arb("1e-22")
            assert reference.rad() < arb("1e-22")
            count += 1
    print("PASS", count, "overlaps of direct weight and correlation integrals at 5%")


def hermite(r, m):
    # Real Hermite projection, following the independent six-null audit
    # in v1.4.0. Process a bin by a convolution of exponential generating
    # functions and discard any power whose degree would trigger BH.
    n = 7
    ctx.cap = 2 * m + 1
    rho = real(r)
    D = -n * rho / (1 - rho)
    assert 0 <= D < 1
    t = arb_series([0, 1])
    masses = [arb_series([1])]
    previous = arb_series([0])
    for j in range(1, n + 2):
        if j <= n:
            u = -quantile(F(j, 140)) / (1 - rho).sqrt()
            upper = (1 + ((u - t) / arb(2).sqrt()).erf()) / 2
        else:
            upper = arb_series([1])
        bin_weight = upper - previous
        previous = upper
        powers = [arb_series([1])]
        for i in range(1, j):
            powers.append(powers[-1] * bin_weight / i)
        masses = [
            sum(masses[a] * powers[b - a] for a in range(min(b + 1, len(masses))))
            for b in range(j)
        ]
    poly = masses[n]
    for i in range(2, n + 1):
        poly *= i
    assert poly.prec >= 2 * m + 1
    out = poly[0]
    multiplier = arb(1)
    for a in range(1, m + 1):
        multiplier *= -(2 * a - 1) * D / n
        out += multiplier * poly[2 * a]
    tail = D ** (m + 1) / (1 - D**2).sqrt()
    assert out.rad() < arb("1e-23")
    return 1 - out + arb(0, tail.upper()), tail


def seven(fine):
    ctx.prec = 512 if fine else 384
    m = 300 if fine else 200
    v, _ = hermite(F(0), m)
    assert v.overlaps(arb(1) / 20)
    x, tail = hermite(F(-131127, 10**6), m)
    assert real(F("0.05014394904800")) < x < real(F("0.05014394904801"))
    print(
        "PASS seven nulls, real series, order",
        2 * m,
        "tail",
        tail.str(5),
        "FDR",
        x.str(26),
    )


def counting():
    # Rows are arbitrary binary threshold profiles, represented by
    # their first passing ranks. A value of k+1 means no pass.
    count = 0
    for k in range(3, 6):
        ranks = range(2, k + 1)
        paths = list(combinations_with_replacement(range(2, k + 2), k - 1))
        states = [(False, row) for row in paths] + [(True, row[::-1]) for row in paths]
        for rows in combinations_with_replacement(states, k - 2):
            b = sum(neg for neg, row in rows)
            N = sum(neg and row[-1] <= k for neg, row in rows)
            hits = []
            for idx, j in enumerate(ranks):
                rank = 2
                for t, x in enumerate(sorted(row[idx] for neg, row in rows), 3):
                    if x <= t:
                        rank = t
                if rank == j:
                    hits.append(j)
            if hits:
                assert len(hits) <= N + int(hits[0] <= k - b)
            count += 1
    print("PASS", count, "multisets of monotone residual paths for k=3,4,5")
    count = 0
    for k in range(3, 7):
        edges = list(combinations(range(k), 2))
        for labels in range(1 << len(edges)):
            masks = [0] * k
            for ell, (u, v) in enumerate(edges):
                if (labels >> ell) & 1:
                    masks[u] |= 1 << v
                    masks[v] |= 1 << u
            deg = 2 * labels.bit_count()
            common = 2 * sum(
                (masks[u] & masks[v]).bit_count()
                for u, v in edges
                if (masks[u] >> v) & 1
            )
            assert k * common >= deg * max(0, 2 * deg - k * k)
            count += 1
    print("PASS", count, "labelled sign graphs for k=3,...,6")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--fine"]):
        raise SystemExit("Use assertions and either --fine or no arguments.")
    fine = bool(sys.argv[1:])
    seven(fine)
    weights(fine)
    counting()
    print("PASS supplementary audit")
