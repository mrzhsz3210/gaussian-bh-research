"""A two-signal, two-sided BH example at 5 percent. Python 3 + python-flint.
See two-sided-203.md for the pathwise truncation, density change and error bounds.
"""

from functools import lru_cache
from itertools import pairwise
from math import comb

from flint import acb, arb, ctx

K, n, L = 203, 201, 26
M = L - 2


def need(condition, message):
    if not condition:
        raise ArithmeticError(message)


def last_rank(c, gate, n, L):
    """Two tied signals. Discard cells with more than M=L-2 nulls below t_L.

    c[j] is the bin CDF of one null. All recurrences are polynomial, so
    unit-mass complex measures may be used. Zero is an unused CDF index.
    """
    M = L - 2
    p = c[L]
    # base[b] is Pr(at most M-b of n-b further nulls pass rank L).
    base = [None] * (M + 1)
    term = (1 - p) ** (n - M)
    base[M] = term
    for b in range(M - 1, -1, -1):
        term = term * p * (n - b - 1) / (M - b)
        base[b] = base[b + 1] + term
    out = 0
    # Remainder miss probabilities with a fixed set of b selected nulls.
    # cache powers and falling binomial products along the reverse recursion.
    eligible = [(j, j - 2 * int(j >= gate)) for j in range(1, L + 1)]
    eligible = [(j, b) for j, b in eligible if 0 < b <= M]
    remain = [base[b] for j, b in eligible]
    for idx in range(len(eligible) - 1, -1, -1):
        j, b = eligible[idx]
        weight = remain[idx]
        u = c[j]
        powers = [weight]
        for _ in range(b):
            powers.append(powers[-1] * u)
        out += comb(n, b) * b * powers[b] / j
        for i in range(idx):
            earlier = eligible[i][1]
            if earlier <= b:
                remain[i] -= comb(n - earlier, b - earlier) * powers[b - earlier]
    return out


@lru_cache(None)
def gauss(order, bits):
    return [arb.legendre_p_root(order, j, weight=True) for j in range(order)]


def verify(bits=176, fine=False, verbose=False):
    ctx.prec = bits
    q = arb(1) / 20
    a = arb(697) / 2500
    mu = arb(91051) / 20000
    rho = -arb(499) / 100000
    # s is the per-coordinate scale in the independent reference measure.
    lam = 1 + (n - 1) * rho
    need(lam > 0 and a * a + (1 - a * a) * rho > 0, "positive definite null block")
    gamma = ((1 - rho) / lam).sqrt()
    beta = (-rho / (1 - rho)).sqrt()
    s = ((1 - a * a) * (1 - rho)).sqrt()
    pi = arb.pi()
    rt = arb(2).sqrt()
    norm = (2 * pi).sqrt()
    tail = lambda u: (u / rt).erfc() / 2
    x = [None] + [rt * (q * j / K).erfcinv() for j in range(1, K + 1)]
    Y = arb(11) / 2
    y0 = arb(27) / 10
    need(mu > x[1] and 0 < mu - x[L] < y0 < Y, "signal gates")
    need(abs(mu - Y) < x[K] and abs(mu - y0) < x[K], "outer region")
    p = lambda j, y: tail((x[j] - a * y) / s) + tail((x[j] + a * y) / s)
    upper = gamma * sum(comb(n, j - 2) * p(j, y0) ** (j - 2) for j in range(L + 1, K + 1))
    loss = upper * 2 / (L + 1)
    need(loss < arb(14) / 10**11, "tail crossing cost")

    # Frequency quadrature. v=j/D after rescaling by gamma.
    D, N = (arb(3) / 2, 23) if fine else (arb(5) / 4, 19)
    freq = []
    for j in range(N + 1):
        v = arb(j) / D
        coeff = (1 + int(j != 0)) * (-v * v / 2).exp() / (D * norm)
        freq.append((acb(0, beta * v / rt), coeff))
    r = (-((2 * pi * D) ** 2) / 2).exp()
    edge = beta * (N + 1) / D
    bound = (-edge * edge / 2).exp() + 2 * p(L, Y)
    need(bound < arb(3) / 4, "contractive high frequencies")
    ferr = 2 * r / (1 - r) + gamma * bound**n
    need(ferr < arb(1) / 10**12, "Fourier tail and aliasing")
    print("K=203 n=201 L=26. All parameters exact rationals.")
    print("Late crossing cost", loss.str(8), "Fourier error", ferr.str(8), flush=True)

    def folded(y, gate):
        pos = [(t - a * y) / (rt * s) for t in x[1 : L + 1]]
        neg = [(t + a * y) / (rt * s) for t in x[1 : L + 1]]
        value = arb(0)
        for iw, cf in freq:
            c = [None] + [((u - iw).erfc() + (v + iw).erfc()) / 2 for u, v in zip(pos, neg)]
            first = last_rank(c, 1, n, L)
            other = first if gate <= 3 else last_rank(c, gate, n, L)
            value += cf * (first.real + other.real)
        return value * (-y * y / 2).exp() / norm

    # The three first signal gates have the same FDP whenever a null is rejected.
    edges = [arb(0)] + [mu - t for t in x[3 : L + 1]] + [Y]
    R = arb(3) / 10 if not fine else arb(1) / 4
    H = a / s
    growth = ((1 + n * H**2) * R**2 / 2 + n * H * beta * N * R / D).exp()
    big = 2 * (2 * N + 1) * growth / (D * 2 * pi)
    outer = arb(0)
    err = arb(0)
    count = 0
    for gate, (low, r) in enumerate(pairwise(edges), 3):
        need(low < r, "partition order")
        num = 1
        while r - low > 2 * num * R / 3:
            num += 1
        for a0 in range(num):
            w = (r - low) / (2 * num)
            mid = low + (2 * a0 + 1) * w
            ratio = w / R
            need(0 < ratio < 1, "power series")
            order = 3
            while True:
                cost = 4 * w * big * ratio ** (2 * order) / (1 - ratio)
                if cost < arb(1) / 10**13:
                    break
                order += 1
                need(order < 100, "quadrature order")
            for t, v in gauss(order, bits):
                outer += v * w * folded(mid + w * t, gate)
            err += cost
            count += order
            if verbose:
                print(
                    "gate",
                    gate,
                    "panel",
                    a0 + 1,
                    "of",
                    num,
                    "order",
                    order,
                    "value",
                    outer.str(14),
                    flush=True,
                )
    need(err < arb(1) / 10**10 and outer.is_finite(), "Gauss error")
    eps = arb(1) / 10**16
    # Couple both shifted normals to the tied example.
    need(12 * (eps + eps * eps) < 13 * eps, "perturbation")
    perturb = 6 * tail(arb(12)) + 4 * K * 13 * eps / norm
    need(perturb < arb(1) / 10**12, "positive definite replacement")
    result = outer - err - ferr - loss - perturb
    print("Gauss nodes", count, "cost", err.str(8), "perturbation", perturb.str(8))
    print(
        "Truncated integral", outer.str(19), "FDR lower expression", result.str(19), flush=True
    )
    need(result > arb(50001) / 10**6 > arb(5000095) / 10**8 > q, "certified nominal excess")
    print(
        "PASS two-sided FDR > 0.050001 > 0.05000095 at q=0.05 with positive definite covariance."
    )
    return result


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fine", action="store_true")
    parser.add_argument("--verbose", action="store_true")
    args = parser.parse_args()
    verify(bits=224 if args.fine else 176, fine=args.fine, verbose=args.verbose)
