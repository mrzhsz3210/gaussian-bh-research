"""Test stronger comparison targets from 0.61 to 5/7 in five dimensions.

The five short remainders use the full-interval bounds checked by
certify.py 5, with the increasing all-null benchmark. See five-gap.md.
"""
from pathlib import Path
from tempfile import TemporaryDirectory
from fractions import Fraction as F
import os
import sys
from contextlib import redirect_stdout
from io import StringIO

ROOT = Path(__file__).resolve().parent
DELTA = F(20, 10**6)


def main():
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    source = ROOT/"night/finite6/top"
    sys.path.insert(0, str(source))
    import certify
    original = certify.lower

    def lower(k, l):
        assert k == 5
        assert original(k, l) == min(3*l-1, F(7, 5)*l, F(1))
        return original(k, l) - DELTA

    certify.lower = lower
    os.environ["OMP_NUM_THREADS"] = "1"
    count = boxes = 0
    pieces = 0
    with TemporaryDirectory() as directory:
        dest = Path(directory).resolve()
        for n in [3, 4]:
            start = F(61, 100)
            for path in sorted((source/"prices"/"5"/str(n)).glob("*.txt")):
                l, r, prices = certify.read(5, path)
                assert start == l < r
                start = r
                # The old proof is still valid on [small, r]. For these
                # five intervals its lower benchmark can be raised there.
                split = n == 4 and F(617, 1000) <= l < F(625, 1000)
                small = r - (F(1, 4000) if r == F(5, 8) else F(1, 20000)) if split else r
                assert l < small <= r
                assert small == r or original(5, small)-original(5, l) >= DELTA
                pieces += int(small < r)
                den = 7*10**6
                assert (l*den).denominator == (small*den).denominator == 1
                test = dest/"row.txt"
                test.write_text(f"{int(l*den)} {int(small*den)} {den}\n"+
                                " ".join(map(str, prices))+"\n", encoding="ascii")
                beginning, ending, p = certify.read(5, test)
                assert beginning == l and ending == small and (p == prices).all()
                mesh = 8192 if split else 4096
                print("Class", n, l, r, "first piece through", small, "margin", DELTA, flush=True)
                output = StringIO()
                try:
                    with redirect_stdout(output):
                        checks = certify.enter(dest, test, 5, (n,), mesh)
                except ArithmeticError:
                    print(output.getvalue(), flush=True)
                    raise
                print(output.getvalue(), end="", flush=True)
                count += 1
                boxes += checks
            assert start == F(5, 7)
    assert count == 19 and pieces == 5
    print("PASS 19 intervals from 61/100 to 5/7. Boxes", boxes)


if __name__ == "__main__":
    main()
