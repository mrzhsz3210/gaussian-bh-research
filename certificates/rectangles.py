"""An independent correlation-integral check of a mixed six-test witness.

No import from the Hermite calculations. All decisions use integer, rational
or outward-rounded real-ball arithmetic. The optional JSON is for display.
"""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import argparse
import json

from flint import arb, arb_series, ctx

RHO = Q(-465724564989442865, 10**18)
SIZES = [1] * 6 + [114]


def real(value):
    return arb(value.numerator) / value.denominator


def pair_density(x, y, center, degree):
    t = arb_series([center, 1], prec=degree + 1)
    den = 1 - t * t
    arg = (2 * t * (x * y) - (x * x + y * y)) / (2 * den)
    return arg.exp() / den.sqrt() / (2 * arb.pi())


def integral(x, y, panels, order):
    """Integrate the density from rho to zero by Taylor's theorem on each panel."""
    half = real(-RHO / (2 * panels))
    total = arb(0)
    for k in range(panels):
        center = -(2 * k + 1) * half
        local = pair_density(x, y, center, order - 1)
        cover = center + arb(0, half.abs_upper())
        assert -1 < cover and cover < 1
        wide = pair_density(x, y, cover, order)
        assert local.prec >= order and wide.prec >= order + 1
        value = sum(
            local[i] * 2 * half ** (i + 1) / (i + 1)
            for i in range(0, order, 2)
        )
        error = wide[order].abs_upper() * 2 * half ** (order + 1) / (order + 1)
        total += value + arb(0, error.abs_upper())
    return total


def boxes(panels, order):
    heights = [real(Q(k, 120)) for k in [0, 1, 2, 3, 4, 5, 6, 120]]
    cuts = {k: (2 * heights[k] - 1).erfinv() * arb(2).sqrt() for k in range(1, 7)}
    cdf = [[x * y for y in heights] for x in heights]
    for i, x in cuts.items():
        for j, y in cuts.items():
            if j < i:
                continue
            cdf[i][j] -= integral(x, y, panels, order)
            cdf[j][i] = cdf[i][j]
            assert 0 < cdf[i][j] < heights[i] * heights[j]
    mass = [
        [
            cdf[i + 1][j + 1] + cdf[i][j] - cdf[i + 1][j] - cdf[i][j + 1]
            for j in range(7)
        ]
        for i in range(7)
    ]
    for i in range(7):
        assert sum(mass[i]).contains(real(Q(SIZES[i], 120)))
        for j in range(7):
            assert mass[i][j] > 0 and mass[i][j].overlaps(mass[j][i])
    assert sum(map(sum, mass)).contains(1)
    return mass


def rank(i, j):
    """One-based indices. Use counts at a rank instead of sorting bins."""
    true = [i, i, j, j]
    alt = [7 if t <= 2 else 4 for t in (i, j)]
    for k in range(6, 0, -1):
        v = sum(x <= k for x in true)
        r = v + sum(x <= k for x in alt)
        if r >= k:
            assert r == k
            return v, k, Q(v, k)
    return 0, 0, Q(0)


def check(panels, order, bits):
    assert __debug__ and panels >= 8 and order >= 16
    ctx.prec = bits
    ctx.cap = order + 5
    mass = boxes(panels, order)
    fdr = arb(0)
    independent = Q(0)
    counts = {}
    for i, j in product(range(7), repeat=2):
        v, r, f = rank(i + 1, j + 1)
        fdr += real(f) * mass[i][j]
        counts[v, r] = counts.get((v, r), arb(0)) + mass[i][j]
        independent += f * SIZES[i] * SIZES[j] / 120**2
    assert fdr > real(Q("0.05000674928594084519411997"))
    assert fdr < real(Q("0.05000674928594084519411998"))
    assert sum(counts.values()).contains(1)
    print("Plackett integral", panels, "panels, Taylor order", order, "bits", bits)
    print("Ranks (false rejections, rejections) and probabilities")
    for vr in sorted(counts):
        print(*vr, counts[vr].str(32))
    print("Independent pair directions", independent)
    print("Mixed FDR", fdr.str(36))
    print("PASS all 49 cells, marginals and strict mixed lower bound")
    return mass


def main():
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--display", type=Path, help="write display data to a new path only")
    args = parser.parse_args()
    a = check(16, 28, 192)
    b = check(23, 34, 256)
    for i, j in product(range(7), repeat=2):
        assert a[i][j].overlaps(b[i][j])
    print("PASS 49 overlapping probability enclosures")
    if args.display:
        data = dict(rho=str(RHO), masses=[[float(u) for u in row] for row in b])
        with args.display.open("x", encoding="utf8") as out:
            json.dump(data, out, separators=(",", ":"))
            out.write("\n")


if __name__ == "__main__":
    main()
