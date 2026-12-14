"""Exact q=1/20 replay for three true nulls among five tests.

Reuse the earlier integer inequalities and brancher. Supply a fresh bivariate
table at h=1/100 from the four-test quadrature, without level interpolation.
"""

import subprocess
import sys
import tempfile
from bisect import bisect_left
from fractions import Fraction as F
from itertools import combinations_with_replacement
from pathlib import Path

import numpy as np
from curves import P, ball, knots, need, quant, table_column
from flint import arb, ctx

HERE = Path(__file__).resolve().parent
OLD = HERE.parent / "research" / "next" / "five"
sys.path.insert(0, str(OLD))
import finite
from k5 import switch
from tail import S, weights

H = F(1, 100)
N = finite.N


def locations():
    x = knots()
    result = [(0, 0, F(0), F(0))]
    for j in range(1, N // 2):
        arg = (arb(j) / (2 * N)).tan_pi()
        at = bisect_left(x, F(str(float(arg))))
        l, r = x[at - 1], x[at]
        u = (arg - ball(l)) / ball(r - l)
        need(u > 0 and u < 1, "bracket for half-angle")
        m = 10**14
        a = F(int((u * m).lower().floor().unique_fmpz()), m)
        b = F(int((u * m).upper().ceil().unique_fmpz()), m)
        need(0 <= a <= b <= 1, "outward weights")
        result.append((at - 1, at, a, b))
    result.append((len(x) - 1, len(x) - 1, F(0), F(0)))
    return result


def endpoints(col, locations, increasing, upper):
    ans = []
    for i, j, a, b in locations:
        first, last = int(col[i]), int(col[j])
        need((last - first) * (1 if increasing else -1) >= 0, "monotonic chord")
        wt = b if increasing == upper else a
        value = (first + wt * (last - first)) * S / P
        v = (
            -(-value.numerator // value.denominator)
            if upper
            else value.numerator // value.denominator
        )
        ans.append(v)
    return ans


def tables():
    loc = locations()
    lower = np.zeros((N, 5, 5), dtype=np.int64)
    upper = np.zeros_like(lower)
    for i, j in combinations_with_replacement(range(1, 6), 2):
        l, h = table_column(H, i, j, limit=5)
        a, b = table_column(H, i, j, True, limit=5)
        # Correlation decreases from +1 to -1 across the full angular grid.
        down = (
            endpoints(l[::-1], loc, False, False)[1:] + endpoints(a, loc, True, False)[::-1][1:]
        )
        up = (
            endpoints(h[::-1], loc, False, True)[:-1] + endpoints(b, loc, True, True)[::-1][:-1]
        )
        lower[:, i - 1, j - 1] = lower[:, j - 1, i - 1] = np.maximum(0, down)
        upper[:, i - 1, j - 1] = upper[:, j - 1, i - 1] = np.minimum(i * S, up)
    need(np.all(upper >= lower), "bivariate boxes")
    return lower, upper


def main():
    ctx.prec = 112
    need(N == 8192 and S == 10**7, "historical scales")
    switch()
    w = weights()
    z = [-quant(H, k) for k in range(1, 6)]
    tab, masses = finite.tables(w, *tables())
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / "verify.exe"
        subprocess.run(
            [
                "g++",
                "-O2",
                "-std=c++17",
                "-ftrapv",
                "-DFINITE",
                str(OLD / "tail.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        with (Path(tmp) / "table.bin").open("wb") as fp:
            np.array([N, S], dtype=np.int64).tofile(fp)
            finite.geometry(z, ball(H)).tofile(fp)
            tab.tofile(fp)
            finite.rounded(z, False).tofile(fp)
            finite.rounded(z, True).tofile(fp)
            for arr in finite.constants(w):
                arr.tofile(fp)
            masses.tofile(fp)
        check = subprocess.run([str(exe)], cwd=tmp, text=True, capture_output=True, check=True)
        need(check.stdout.startswith("PASS "), "three-null certificate")
        print(check.stdout.strip())
    print("PASS K=5, n=3, q=1/20, independent angular input at the exact level, FDR/h <= 4.999")


if __name__ == "__main__":
    main()
