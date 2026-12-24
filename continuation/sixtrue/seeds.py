"""Generate small integer seeds for all continuous checks. No optimized floats."""

import sys
from argparse import ArgumentParser
from array import array
from functools import lru_cache
from pathlib import Path

from flint import arb, ctx

assert __debug__ and sys.byteorder == "little" and array("q").itemsize == 8
P = 1 << 34
H = 1 << 16
ONE = 140 * H
A = 1 << 15
NMAX = 1 << 18
L = 1 << 14
J = 1 << 12


def near(x):
    i = int((x.mid() + arb(1) / 2).floor().unique_fmpz())
    assert abs(x - i) < 1
    return i


def dump(out, values):
    array("q", values).tofile(out)


def base(path):
    rt = arb(2).sqrt()
    with path.open("wb") as out:
        dump(out, [P, H, A, NMAX, L, J, near(arb.pi() * P)])
        dump(out, (near((arb(i) / A).sin_pi() * P) for i in range(A + 1)))
        dump(
            out,
            (
                near((1 - (arb(i) / (2 * NMAX)).cos_pi()) * (1 << 60))
                for i in range(2 * NMAX + 1)
            ),
        )
        dump(out, (near(70 * P * (-arb(i) / J).exp()) for i in range(32 * J + 1)))
        dump(
            out,
            (
                near((1 + (arb(i) / (L * rt)).erf()) * (P // 2))
                for i in range(8 * L + 1)
            ),
        )
        assert 70 * P * arb(-32).exp() < 1
        assert P * (arb(8) / rt).erfc() / 2 < 1
    print("PASS common", A, NMAX, P, path.stat().st_size, flush=True)


@lru_cache(None)
def quantile(i):
    assert 0 < i < ONE
    z = -arb(2).sqrt() * (2 * arb(i) / ONE).erfcinv()
    assert abs(z) < 6
    return z


def spec(i, j):
    u, v = quantile(i), quantile(j)
    a = arb(0) if i + j == ONE else (u + v) ** 2 / 8
    b = arb(0) if i == j else (u - v) ** 2 / 8

    def value(x):
        if x == 0:
            return 0
        k = near(x * (1 << 57))
        assert 1 < k < 1 << 62
        return k

    if a == 0 and b == 0:
        bound = arb(0)
    else:
        t = arb(0)
        for x in (a, b):
            if x == 0:
                continue
            t = t.max(x.sqrt() + 1 / x.sqrt())
        bound = 35 * arb.pi() * (-a - b).exp() * t
    n = A
    while n < NMAX and 10 * bound * P / (8 * n * n) > 3000:
        n *= 2
    err = near(10 * bound * P / (8 * n * n)) + 1
    assert err >= 10 * bound * P / (8 * n * n)
    return value(a), value(b), n, err


def sections(path, nodes):
    levels = sorted({t for t in nodes if t not in [0, ONE]})
    with path.open("wb") as out:
        ts = [i * H for i in range(1, 8)]
        dump(out, [P, H, len(levels)])
        dump(out, [near(P * quantile(t)) for t in ts])
        for k, i in enumerate(ts):
            for j in ts[k:]:
                dump(out, spec(i, j))
        for t in levels:
            dump(out, [t, near(P * quantile(t))])
            for i in ts:
                dump(out, spec(i, t))
    print("PASS inputs", len(levels), path.stat().st_size, flush=True)


if __name__ == "__main__":
    ap = ArgumentParser()
    ap.add_argument("--common", type=Path)
    ap.add_argument("--sections", type=Path)
    ap.add_argument("--nodes", type=int, nargs="*", default=[])
    ap.add_argument("--fine", action="store_true")
    args = ap.parse_args()
    ctx.prec = 192 if args.fine else 128
    if args.common:
        base(args.common)
    if args.sections:
        sections(args.sections, args.nodes)
