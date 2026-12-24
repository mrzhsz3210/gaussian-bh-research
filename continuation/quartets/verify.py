"""Rebuild the four-vertex certificates for the unpublished 5% comparison.

No solver, network or cache is used in the default verification. The separate
--suggest NEW_DIRECTORY mode is an optional search for alternative multipliers.
"""

import argparse
import json
import sys
from pathlib import Path

import numpy as np
from flint import ctx

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "through70"), str(HERE.parent)]

import final_rank
import graphs
import last
import layers
import levels
import prior
import response
import satellites
import support
from prior import up
from support import V

FIRST = 61
LAST = 84
CLIP = 73


def prepare(fine):
    ctx.prec = 160 if fine else 108
    weights = last.curve(fine)
    counts = satellites.verify(weights, fine)
    print("Two nonnegative slopes, boxes and largest certified fee in 1e-8", flush=True)
    for (n, c), t in zip(counts, satellites.BOUNDS):
        print(n, c, t * 100)
    proj, M, rare = support.data(fine)
    points = [(0, 0), (7, 0), (10, 0), (12, 3), (14, 5)]
    h = response.compute(fine, points, M)
    a, b = final_rank.positive(weights, fine)
    end = final_rank.orientation(weights, fine)
    trio, g = final_rank.trios(weights, fine)
    single = final_rank.single(weights, fine)
    print(
        "Density correction, exceptional probability and single-edge fee in 1e-6",
        int(h[0, 0]),
        rare,
        int(single.max()),
        flush=True,
    )
    return (proj, h, np.array(points), M, rare), (a, b, end, trio, g, single)


def small(k, bundle, other):
    # q <= 1/40. Retain the savings of q/p in each prior payment.
    # One orientation of an edge with negative slope passes with
    # probability at most p. Bound the other probability by one.
    i, c, e, j = bundle
    _, ratio, _, _, rare = other[0]
    m = max(V, int(ratio[0, 0]))
    simple = c + i[-1]
    tri = up(e[:, :, 0].max(axis=0), 2) + c + up(i[-1], 20)
    wedge = (
        np.maximum(
            up(j[:, :, 0].max(axis=0) * m, 2 * V), up(i[-1] * rare * (k - 2), 2 * V)
        )
        + c
        + up(i[-1] * 21, 40)
    )
    return up(
        13 * max(3 * int(tri.max()), 2 * int(wedge.max()), 2 * int(simple.max())), 20
    )


def table(k, fine, other):
    bundle = prior.build(k, fine)
    costs = levels.estimate(k, fine, (bundle, *other))
    return costs, small(k, bundle, other)


def report(k, fine, other, cert, search=None):
    assert last.LO <= k <= last.HI and V == graphs.L == 10**6
    costs, minor = table(k, fine, other)
    proj = other[0][0]
    if search:
        from suggest import solve

        cert = solve(k, proj, costs)
        (search / f"{k}.json").write_text(
            json.dumps(cert, separators=(",", ":")) + "\n", encoding="ascii"
        )
    full = graphs.check(k, proj, costs, cert)
    upper = 10**9 + up(max(4 * minor, full) * (k - 1) * 10**9, 1200 * V)
    lbase, extra, large = layers.lower(k, fine)
    early = layers.lower(k, fine, q=layers.H, add=False)[-1]
    lower = min(early, large)
    r, n = layers.parameter(k)
    line = [k, r, n, minor, full, upper, early, lbase, extra, large, lower - upper]
    if k <= CLIP:
        exact, a, b = layers.clipped(k)
        line.extend([a, b, exact, exact - upper])
    print(*line, flush=True)
    return min(line[-1], lower - upper)


def main():
    if not __debug__:
        raise SystemExit("Run without -O.")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--fine", action="store_true")
    ap.add_argument("--only", type=int, nargs="+", choices=range(FIRST, LAST + 1))
    ap.add_argument("--suggest", type=Path, metavar="NEW_DIRECTORY")
    args = ap.parse_args()
    if args.suggest:
        args.suggest.mkdir(parents=True, exist_ok=False)
        certs = {}
    else:
        certs = json.loads((HERE / "multipliers.json").read_text("ascii"))
        assert set(certs) == {str(k) for k in range(FIRST, LAST + 1)}
    print("Precision", 160 if args.fine else 108, flush=True)
    other = prepare(args.fine)
    print(
        "K r n | minor x1e6, full x4e6 | upper, early, base, extra, large, gap x1e9 | clipped r n lower gap"
    )
    gaps = [
        report(k, args.fine, other, certs.get(str(k)), args.suggest)
        for k in args.only or range(FIRST, LAST + 1)
    ]
    print("Minimum gap in 1e-9", min(gaps))
    assert min(gaps) > 2000000
    print("PASS", len(gaps), "dimensions")


if __name__ == "__main__":
    main()
