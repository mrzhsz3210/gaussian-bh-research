"""Numerical cross-check for the rank-two seven-test example.

Usage: python -B seven_crosscheck.py
Only SciPy and Python's standard library are needed. This independent
floating-point calculation uses one-dimensional integration over X and a
conditional Gaussian line partition in Z. It does not import the original
witness programs. The differences and quadrature estimates are diagnostics,
not rigorous error bounds or proofs for intervals of q.
"""
from bisect import bisect_right
from functools import lru_cache
from math import exp, fsum, inf, pi, sqrt
from scipy.integrate import quad
from scipy.special import ndtr, ndtri


@lru_cache(None)
def score(i, j, k, u_after_gate):
    # Each argument is the first BH rank at which the entry passes.
    # 8 denotes no passing rank. Use integer ranks for all comparisons,
    # including the alternatives which lie exactly on BH thresholds.
    true = (i, i, j, j, k)
    alt_a = 8 if i <= 2 else (2 if u_after_gate else 4)
    alt_b = 8 if j <= 2 else 4
    ordered = sorted((*true, alt_a, alt_b))
    r = max([0] + [s for s, t in enumerate(ordered, 1) if t <= s])
    return sum(t <= r for t in true) / max(r, 1)


def line_mass(left, right):
    # Avoid subtracting two numbers close to one in the upper tail.
    if left > 0:
        return ndtr(-left) - ndtr(-right)
    return ndtr(right) - ndtr(left)


def ratio(q, a, b, gate, tol=2e-13):
    """FDR/q and QUADPACK's error estimate, for the stated parameters."""
    if not (0 < q < gate < 1 and 0 < a < 1 and 0 < b < 1):
        raise ValueError("Need 0 < q < gate < 1 and positive a,b less than one")
    s, t = sqrt(1 - a*a), sqrt(1 - b*b)
    cuts = [float(ndtri(k*q/7)) for k in range(1, 8)]
    threshold = float(ndtri(gate))
    # V and W cuts as lines in (X,Z). Their vertical order only changes
    # at intersections. The other two families of cuts are vertical.
    crossings = [(t*y + s*w)/(a*t + b*s) for y in cuts for w in cuts]
    limit = 40.0
    grid = sorted(set([-limit, limit, -16., -8., -4., 0., 4., 8., 16.]
                      + [x for x in [*crossings, *cuts, threshold] if abs(x) < limit]))

    def integrand(x):
        i = 1 + bisect_right(cuts, x)
        changes = [((y - a*x)/s, 1, 0) for y in cuts]
        changes += [((b*x - w)/t, 0, -1) for w in cuts]
        changes.sort()
        # At Z=-infinity V starts below all seven cuts, W above them all.
        j, k = 1, 8
        left = -inf
        pieces = []
        for right, dj, dk in [*changes, (inf, 0, 0)]:
            fdp = score(i, j, k, x > threshold)
            if fdp:
                pieces.append(fdp * line_mass(left, right))
            left, j, k = right, j + dj, k + dk
        return fsum(pieces) * exp(-x*x/2) / (sqrt(2*pi) * q)

    values, errors = zip(*(quad(integrand, l, r, epsabs=tol/len(grid),
                                epsrel=tol, limit=200)
                           for l, r in zip(grid, grid[1:])))
    return fsum(values), fsum(errors)


def main():
    fixed = (9/20, 1/6, 1/2)
    # Exact fractions as in the rounded moving example in verify_margin.py.
    rounded = (175842767077388189/250000000000000000,
               221910376540205709/500000000000000000,
               1007962498193/500000000000000000)
    for q, cfg, reference, tolerance in [
            (1e-7, fixed, 1.0001870150385367, 3e-12),
            (0.05, fixed, 0.9202650220672437, 3e-12),
            (1e-24, rounded, 1.0018396756, 2e-10)]:
        value, err = ratio(q, *cfg)
        diff = abs(value - reference)
        print(f"q={q:g}  FDR/q={value:.15f}  FDR={q*value:.15g}"
              f"  estimated integration error (ratio)={err:.2g}"
              f"  discrepancy from logged ratio={diff:.2g}")
        if not diff < tolerance:
            raise ArithmeticError("Numerical discrepancy; inspect the calculation")
    print("PASS three numerical comparisons. No interval certificate is claimed.")


if __name__ == "__main__":
    main()
