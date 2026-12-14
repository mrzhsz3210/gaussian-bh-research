"""Reconstruct the six-null benchmark at five percent from exact decimal correlations."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb

from flint import acb, arb, ctx

K = 6


def need(test, message):
    if not test:
        raise ArithmeticError(message)


def crossing(cumulative, total):
    miss = [1] * (K + 1)
    for k in range(K - 1, -1, -1):
        miss[k] = total ** (K - k) - sum(
            comb(K - k, j - k) * cumulative[j - 1] ** (j - k) * miss[j]
            for j in range(k + 1, K + 1)
        )
    return total**K - miss[0]


def histogram():
    # Different from the recursion. Compute the coefficients of the event
    # polynomial by counting every assignment to the seven decision bins.
    h = Counter()
    for bins in product(range(1, 8), repeat=6):
        if any(x <= j for j, x in enumerate(sorted(bins), 1)):
            h[tuple(bins.count(i) for i in range(1, 8))] += 1
    need(sum(h.values()) == 6 * 7**5, "independent uniform bin check")
    return h


def expanded(h, cdf, total):
    masses = [b - a for a, b in zip([0, *cdf], [*cdf, total])]
    powers = [[v**j for j in range(K + 1)] for v in masses]
    value = 0
    for key, count in h.items():
        term = count
        for i, j in enumerate(key):
            if j:
                term *= powers[i][j]
        value += term
    return value


def evaluate(r, d, N, bits, h):
    ctx.prec = bits
    rho = arb(r.numerator) / r.denominator
    lam = 1 + (K - 1) * rho
    need(lam > 0 and rho < 0, "negative equicorrelation domain")
    scale = (1 - rho).sqrt()
    beta = (-rho / lam).sqrt()
    gamma = (1 + K * beta**2).sqrt()
    pi = arb.pi()
    rt = arb(2).sqrt()
    cut = [-rt * (arb(j) / 60).erfcinv() / scale for j in range(1, K + 1)]
    value = arb(0)
    for j in range(N + 1):
        t = arb(j) / d
        w = beta * t
        total = (-w * w / 2).exp()
        cdf = [total * (acb(-x, w) / rt).erfc() / 2 for x in cut]
        v = crossing(cdf, total)
        other = expanded(h, cdf, total)
        need(v.overlaps(other), "bin and last-crossing computations disagree")
        use = v if d == 5 else other
        value += (1 + int(j > 0)) * (-t * t / 2).exp() * use.real
    value *= gamma / (d * (2 * pi).sqrt())
    ratio = (-((2 * pi * d) ** 2) / (2 * gamma**2)).exp()
    err = 2 * ratio / (1 - ratio) + gamma * (arb(N) / d / rt).erfc()
    answer = (value - err).union(value + err)
    need(answer.is_finite() and err < arb(1) / 10**24, "quadrature error")
    print(
        "rho",
        r,
        "step 1/" + str(d),
        "N",
        N,
        "bits",
        bits,
        "error",
        err.str(6),
        "interval",
        answer.str(26),
    )
    return answer


def main():
    h = histogram()
    print("PASS 7^6 = 117649 labelled cells,", sum(h.values()), "with a crossing")
    results = []
    for rho, lower in [("-0.1364", 50145346870187792), ("-0.136414", 50145346871200331)]:
        a = evaluate(Fraction(rho), 5, 55, 208, h)
        b = evaluate(Fraction(rho), 6, 72, 256, h)
        need(a.overlaps(b), "disjoint grids")
        for value in (a, b):
            need(arb(lower) / 10**18 < value < arb(lower + 1) / 10**18, "decimal bounds")
        results.append(b)
    need(results[1] > results[0] > arb(5014534) / 10**8, "lower bounds")
    print("PASS two nearby matrices, no optimization or mixed upper bound assumed.")


if __name__ == "__main__":
    main()
