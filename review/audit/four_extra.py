"""Independent checks with no imports from the submitted proof."""

import sys
from fractions import Fraction as F
from itertools import product
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "extension"))

from direct_seven import bivar, num, quantile


def require(test, item):
    if not test:
        raise ArithmeticError(item)


def run():
    # Only ranks change within the model, so bins 1 to 5 include 0 and 1.
    checks = 0
    for p in product(range(1, 6), repeat=3):
        ss = sorted(p)
        base = any(a <= j for j, a in enumerate(ss, 1))
        j0 = max([0] + [j for j, a in enumerate(ss, 1) if a <= j + 1])
        for a in range(1, 6):
            r = max([0] + [j for j, x in enumerate(sorted(p + (a,)), 1) if x <= j])
            val = F(sum(x <= r for x in p), max(r, 1))
            req = F(j0, j0 + 1) if a <= j0 + 1 else F(base)
            require(req == val, (p, a, r, req, val))
            checks += 1
    print("PASS single alternative formula at", checks, "ordered bin states.")
    # At the ends of a level segment the ratio h/r can be anywhere in [2/3,1].
    # Enumerate every combination of classifications jointly consistent with some ratio.
    # Those classifications are constant between cut-ratio breakpoints i/j.
    breaks = sorted(
        {F(2, 3), F(1)}
        | {F(i, j) for i in range(1, 5) for j in range(1, 5) if 2 * j <= 3 * i <= 3 * j}
    )
    probes = breaks + [(x + y) / 2 for x, y in zip(breaks, breaks[1:])]
    cnt = 0
    for a in probes:
        cuts = sorted({F(0), F(5)} | {F(j) for j in range(1, 5)} | {a * j for j in range(1, 5)})

        def bins(x, k):
            return next((j for j in range(1, 5) if x <= k * j), 5)

        states = sorted({(bins(v, 1), bins(v, a)) for v in cuts[1:]})
        for layer in product(states, repeat=3):
            u, v = zip(*layer)
            for b in range(1, 6):
                r = max([0] + [j for j, y in enumerate(sorted(v + (b,)), 1) if y <= j])
                f = F(sum(y <= r for y in v), max(r, 1))
                su = sorted(u)
                H = max(
                    [F(any(y <= j for j, y in enumerate(su, 1)))]
                    + [F(j, j + 1) for j, y in enumerate(su, 1) if y <= j + 1]
                )
                loss = F(0)
                for i in range(3):
                    s, t = sorted(u[j] for j in range(3) if i != j)
                    if s >= 4 and t == 5 and ((u[i] == 1 and b <= 2) or (u[i] == 2 and b > 2)):
                        loss += F(1, 2)
                if max(u[:2]) <= 2 and u[2] == 5 and b <= 3:
                    loss += F(1, 3)
                if u[0] == 3 and u[1] in [2, 3] and u[2] == 5 and b > 3:
                    loss += F(2, 3)
                require(f + loss <= H, (a, layer, b, f, loss, H))
                cnt += 1
    print(
        "PASS middle level comparison and disjoint losses:",
        cnt,
        "tests across",
        len(probes),
        "rational cut orders.",
    )
    q = num(F(1, 20))
    rho = num(F(-1, 5))
    z = quantile(q)
    w = quantile(q / 2)
    p = q + bivar(q, q, z, z, rho) - 2 * bivar(q / 2, q, w, z, rho)
    require(p > q, "strict global-null excess")
    print("Attainable global-null value with two equal pairs at rho=-1/5:", p.str(20))
    print("PASS additional independent K=4 checks.")


if __name__ == "__main__":
    run()
