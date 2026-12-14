"""Interpolate a better five-null benchmark on the early middle bands.
The mixed endpoints remain those of the trivariate angular certificates.
"""
from fractions import Fraction as F
from pathlib import Path
from functools import lru_cache
import json
import sys
from flint import ctx, arb
import five_transfer as compare

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT/"dawn/audit"))
from hermite import checked


@lru_cache(None)
def equicorrelation(tick):
    # Five tests, correlation -1/6. The discarded likelihood-ratio norm
    # is at most (5/7)^(m+1) / sqrt(1-(5/7)^2).
    value = checked(F(tick, 10**6), F(-1, 6), n=5, m=70)
    assert value.rad() < arb(1)/10**10
    return value


def main(fine):
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    # Compare both methods on the same supplied angular endpoint targets.
    compare.PARTS = 18
    if fine:
        compare.PARTS, compare.PANELS, compare.DEGREE = 24, 9, 20
    left = 50000
    gap_abs, gap_rel = [], []
    lifted = 0
    grid = 0
    print("Transfer panels", compare.PARTS, "lift step", 100 if fine else 200)
    print("All displayed margins are floored in units of 1e-12.")
    for p in sorted(compare.BASE.glob("band*.json"), key=lambda file: int(file.stem[4:].split("_")[0])):
        ctx.prec, ctx.cap = (224 if fine else 160), compare.DEGREE+4
        d = json.loads(p.read_text(encoding="utf-8-sig"))
        l, r = d["q"]
        assert l == left < r
        left = r
        a, ratio = compare.check_band(d)
        gain = 0
        if l < 205000:
            assert r <= 205000
            x, y = compare.lower_endpoints(l, r, F(d["rho"], 10000))
            step = 100 if fine else 200
            assert (r-l) % step == 0
            margins = []
            for t in range(l, r+1, step):
                line = ((r-t)*x+(t-l)*y)/(r-l)
                margins.append(equicorrelation(t)-line)
            grid += len(margins)-1
            # For this correlation and range a uniform second derivative
            # bound of 270 suffices. The secant error is at most M*h^2/8.
            error = compare.ball(F(270, 8)*F(step, 10**6)**2)
            gain = min(compare.floor((m-error)*10**12) for m in margins)
            assert gain > 0
            lifted += 1
        a += gain
        ratio += gain*10**6//r
        assert a >= 30000000 and ratio >= 60000000, (l, r, a, ratio)
        gap_abs.append(a)
        gap_rel.append(ratio)
        print(l, r, "gain", gain, "absolute", a, "relative", ratio, flush=True)
        compare.path.cache_clear()
        compare.bound.cache_clear()
        compare.quantile.cache_clear()
    assert left == 614000 and len(gap_abs) == 79 and grid == (1550 if fine else 775)
    print("Equicorrelated lower bounds for", lifted, "bands,", grid, "subintervals")
    print("PASS four true nulls among five. Absolute", min(gap_abs), "relative", min(gap_rel))


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["--fine"]):
        raise SystemExit("Use --fine or no options")
    main(bool(sys.argv[1:]))
