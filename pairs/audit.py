"""Direct rank counts on fully labelled bins, independent of the interval modules.

Every entry is the first rank passed (7 = fails all). Work with FDP times 60.
This finite check does not test the continuous Gaussian estimates.
"""

from itertools import product, combinations_with_replacement
from collections import Counter


def need(ok, key):
    if not ok:
        raise ArithmeticError(key)


def fdp(bins):
    for r in range(6, 0, -1):
        if sum(v <= r for v in bins) >= r:
            need(sum(v <= r for v in bins) == r, "last crossing")
            return (60 // r) * sum(v <= r for v in bins[:4])
    return 0


def main():
    bins = range(1, 8)
    cells = {b: fdp(b) for b in product(bins, repeat=6)}
    need(len(cells) == 117649, "full cells")
    need(
        all(
            cells[(a, b, c, d, x, y)]
            == cells[(b, a, c, d, x, y)]
            == cells[(c, d, a, b, x, y)]
            for a, b, c, d, x, y in cells
        ),
        "pair permutations",
    )
    single = {1: 60, 2: 60, 3: 40, 4: 30, 5: 0, 6: 0, 7: 0}
    for i, j in product(bins, repeat=2):
        best = max(cells[(i, i, j, j, x, y)] for x, y in product(bins, repeat=2))
        both = 240 // max(4, i, j) if max(i, j) <= 6 else 0
        need(best == max(single[min(i, j)], both), "two-pair oracle")
    caps = []
    for i in range(1, 7):
        caps.append(
            max(
                2 * cells[(i, i + 1, *z)]
                - cells[(i, i, *z)]
                - cells[(i + 1, i + 1, *z)]
                for z in product(bins, repeat=4)
            )
        )
    need(caps == [0, 0, 0, 15, 24, 20], "symmetrization")
    witness = 0
    for i, j in product(bins, repeat=2):
        p = sorted([i, i, i, j, j, j])
        rejects = any(v <= r for r, v in enumerate(p, 1))
        need(
            int(rejects)
            == int(i <= 3)
            + int(j <= 3)
            + int(max(i, j) <= 6) * (1 - int(i <= 3) - int(j <= 3)),
            "three-plus-three event",
        )
        witness += 1
    print(
        "PASS",
        len(cells),
        "labelled bins for four true and two false nulls,",
        witness,
        "global-null bin pairs",
    )
    xs = set(combinations_with_replacement(bins, 3))
    paths = sorted(xs | {x[::-1] for x in xs})
    counts = Counter()
    for a, b in product(paths, repeat=2):
        losses = [
            single[k] - cells[(k, k, 7, 7, a[k - 2], b[k - 2])] for k in (2, 3, 4)
        ]
        need(min(losses) >= 0 and sum(losses) % 10 == 0, "loss scale")
        ell = sum(losses) // 10
        counts[ell] += 1
        end = any(s[0] > 4 >= s[2] for s in (a, b))
        need(ell >= 1 - int(ell == 0) + 2 * int(not end), "change at rank four")
        for x, y in ((a, b), (b, a)):
            near = x[0] > 3 >= x[1]
            far = y[1] > 4 >= y[2]
            if ell == 0:
                need(
                    (near and far) or (y[0] > 3 >= y[1] and x[1] > 4 >= x[2]),
                    "distinct switches",
                )
            need(min(ell, 2) >= 1 - int(ell == 0) + int(x[0] <= 3), "early credit")
    need(len(paths) == 161 and sum(counts.values()) == 25921, "path coverage")
    print("Loss multiplicities", sorted(counts.items()))
    print(
        "PASS all 25921 pairs of unrestricted monotone three-sample paths in seven symbols"
    )


if __name__ == "__main__":
    main()
