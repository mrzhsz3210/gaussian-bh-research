"""A single-signal example at K=27 and q=10^-6. Two quadrature checks."""

from itertools import pairwise
from math import comb

from check_small import rule, scores
from flint import acb, arb, ctx


def need(ok, what):
    if not ok:
        raise ArithmeticError(what)


def forward(K, c, gate):
    # Eliminate later crossings in increasing-rank order. The diagonal term
    # b=0 never contributes or affects a term with more selected true nulls.
    n = K - 1
    rows = []
    out = 0
    for j in range(1, K + 1):
        b = j - int(j >= gate)
        if not 1 <= b <= n:
            continue
        d = b * c[j] ** b / j - sum(comb(b, r) * z * c[j] ** (b - r) for r, z in rows if r <= b)
        out += comb(n, b) * d
        rows.append((b, d))
    return out


def main():
    ctx.prec = 160
    K = 27
    q = arb(1) / 10**6
    a = arb(17) / 25
    mu = arb(9)
    s = (1 - a * a).sqrt()
    rt = arb(2).sqrt()
    norm = (2 * arb.pi()).sqrt()
    cuts = [rt * (2 * q * j / K).erfcinv() for j in range(1, K + 1)]
    edges = [arb(-2)] + [mu - t for t in cuts] + [arb(7)]
    val = arb(0)
    total = arb(0)
    err = arb(0)
    order = 23
    radius = arb(1) / 2
    upper = ((1 + (K - 1) * (a / s) ** 2) * radius**2 / 2).exp() / norm
    count = 0
    for gate, (lo, hi) in enumerate(pairwise(edges), 1):
        need(lo < hi, "breakpoint order")

        def joint(y, analytic, gate=gate):
            u = a * y
            c = [None] + [((t - u) / (rt * s)).erfc() / 2 for t in cuts]
            return (-y * y / 2).exp() * scores(K, c, gate, False) / norm

        part = acb.integral(joint, lo, hi, abs_tol=1e-23, rel_tol=1e-14)
        need(part.is_finite() and part.imag.contains(0), "complex ball integral")
        total += part.real
        num = 1
        while hi - lo > 2 * num * radius / 3:
            num += 1
        w = (hi - lo) / (2 * num)
        ratio = w / radius
        need(0 < ratio < 1, "Taylor radius")
        for i in range(num):
            middle = lo + (2 * i + 1) * w
            for z, wt in rule(order, ctx.prec):
                y = middle + w * z
                c = [None] + [((t - a * y) / (rt * s)).erfc() / 2 for t in cuts]
                val += w * wt * (-y * y / 2).exp() * forward(K, c, gate) / norm
            err += 4 * w * upper * ratio ** (2 * order) / (1 - ratio)
            count += order
    first = total / q
    second = (val - err).union(val + err) / q
    print("K 27, q 1/1000000, a 17/25, mu 9. Restricted to -2 <= Z <= 7.")
    print("Arb integral and reverse recursion", first.str(19))
    print("Gauss rule and forward recursion", second.str(19), "nodes", count)
    need(first.overlaps(second) and err / q < arb(1) / 10**10, "quadratures")
    target = arb(100062) / 100000
    need(first > target and second > target > 1 + comb(K, 2) * q, "strict margin")
    print("PASS FDR/q > 1.00062 > 1.000351 >= s_27(q)/q")


if __name__ == "__main__":
    main()
