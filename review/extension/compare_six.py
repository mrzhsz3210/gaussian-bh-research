"""A mixed six-test example above q, below a feasible all-null configuration."""

from fractions import Fraction as F
from functools import lru_cache
from itertools import product

from flint import arb

from direct_seven import bivar, need, num, quantile

q = F(1, 20)
h = q / 6


def value(mixed, rho):
    cuts = [F(0)] + [j * h for j in range(1, 7)] + [F(1)]

    @lru_cache(None)
    def C(i, j):
        if not i or not j:
            return arb(0)
        x = num(cuts[i])
        y = num(cuts[j])
        if i == 7:
            return y
        if j == 7:
            return x
        return bivar(x, y, quantile(x), quantile(y), num(rho))

    out = arb(0)
    for i, j in product(range(1, 8), repeat=2):
        u, v = cuts[i], cuts[j]
        nulls = [u, u, v, v] if mixed else [u] * 3 + [v] * 3
        ps = nulls + ([1 if t <= 2 * h else 4 * h for t in (u, v)] if mixed else [])
        r = max([0] + [k for k, t in enumerate(sorted(ps), 1) if t <= k * h])
        mass = C(i, j) - C(i - 1, j) - C(i, j - 1) + C(i - 1, j - 1)
        out += mass * num(F(sum(t <= r * h for t in nulls), max(r, 1)))
    return out


if __name__ == "__main__":
    mixed = value(True, F(-1, 2))
    glob = value(False, F(-1, 5))
    print("mixed using -1/2:", mixed.str(18))
    print("all-null using -1/5:", glob.str(18))
    need(mixed > num(q) and mixed < glob, "ordering")
    print("PASS q < mixed < feasible all-null.")
