"""Compare the original archive log with the second compiler and count the stress-test cells.
No extracted files or execution of the submitted source are necessary.
"""

import re
import sys
from fractions import Fraction as F
from pathlib import Path
from zipfile import ZipFile

from check_original import run

LOG = Path(__file__).resolve().parents[1] / "logs"


def summary(lines, total):
    rows = [x.split() for x in lines if x.startswith("OK ")]
    last = F(4, 7)
    count = 0
    for n, v in enumerate(rows, 1):
        l = max(F(1, 20), last * F(49, 50))
        if (
            int(v[1]) != n
            or abs(F(v[2]) - l) > F(1, 10**14)
            or abs(F(v[3]) - last) > F(1, 10**14)
            or not l < last
        ):
            raise ValueError(v)
        count += int(v[5])
        last = l
    if last != F(1, 20) or len(rows) != 121 or count != total or any("FAILED" in x for x in lines):
        raise ValueError("incomplete sweep")
    print("PASS", len(rows), "intervals,", count, "tested cells")


def main(path):
    run(path)
    with ZipFile(path) as z:
        base = z.read("BH4/round2/sweep.txt").decode("ascii").splitlines()

    def canonical(rows):
        return [re.sub(r"\s+time=[0-9.eE+-]+$", "", s) for s in rows]

    ms = (LOG / "sweepMS.txt").read_text(encoding="ascii").splitlines()
    if canonical(ms) != canonical(base) or len(ms) != 835:
        raise ValueError("MSVC comparison")
    print("PASS MSVC vs archive:", len(ms), "lines identical after removing times")
    summary(ms, 43923622)
    summary((LOG / "stress.log").read_text(encoding="ascii").splitlines(), 45637073)


if __name__ == "__main__":
    main(sys.argv[1])
