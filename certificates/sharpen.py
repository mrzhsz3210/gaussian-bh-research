"""Recheck six stricter goals with the existing continuous kernels.

The five new unlabelled truth inequalities and one new BB gate
inequality are additional to, and depend on, the earlier proof chain.
"""

from array import array
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT/"dawn"/"n4"))
import center
import sharp
from reproduce import build, hashes, tables, init

GOALS = {
    "AA": (241497, (2912, 115951)),
    "CC": (305343, (16206, 38811)),
    "BC": (301937, (10398, 17126, 29501, 1398)),
    "AB": (268516, (12302, 41715, 552, 37275)),
    "AC": (281398, (25115, 33227, 3216, 17404)),
    "BB": (301050, (22669, 36641)),
}


def data(group):
    if group == "gate":
        header, rows, args = sharp.inputs("gate")
        r = list(rows[1])
        assert header == [4] and r[:2] == [2400, 120000] and r[-1] == 2*22755
        r[-1] = 2*GOALS["BB"][1][0]
        selected = [(1, *cols) for i, *cols in args if i == 2]
        assert len(selected) == 173 and selected[0][1] == 2400
        assert selected[-1][1] == 119996
        print("Revised first BB gate", r[-1]//2, flush=True)
        return header, [r], selected
    assert group in ("a", "b")
    header, rows = center.inputs(group)
    for name, row in zip(center.groups[group], rows, strict=True):
        assert row[-1] - 36 == GOALS[name][0]
        row[-1] -= 36
        print("Revised triple", name, row[-1], flush=True)
    return header, rows, []


def run(group):
    header, rows, args = data(group)
    with TemporaryDirectory() as job:
        folder = Path(job)
        if group == "gate":
            sharp.verify("gate", folder, (header, rows, args))
            return
        build(folder, "triple")
        with (folder/"triple.txt").open("w", encoding="ascii") as f:
            print(len(rows), *header, file=f)
            for row in rows:
                assert all(type(z) is int for z in row)
                print(*row, file=f)
        tables.A = 32768
        init()
        common = folder/"inputs.bin"
        with common.open("wb") as f:
            array("q", tables.common()).tofile(f)
            tables.level().tofile(f)
        digest = sha256(common.read_bytes()).hexdigest()
        assert digest == hashes["triple"]
        print("sha256", digest, flush=True)
        proc = subprocess.run([str(folder/"triple.exe")], cwd=folder, text=True,
                              stdout=subprocess.PIPE, check=True)
        print(proc.stdout, end="")
        print(sharp.inspect("triple", rows, [], proc.stdout.splitlines()))


def audit():
    """Audit the recorded tree counts and reconcile each row, including unchanged inputs."""
    center.audit()
    sharp.audit()
    for group in ("a", "b", "gate"):
        part = "gate" if group == "gate" else "triple"
        header, rows, args = data(group)
        log = (ROOT/"logs"/("sharpen-"+group+".txt")).read_text(encoding="utf8").splitlines()
        pos = log.index("sha256 "+hashes[part])+1
        while log[pos].startswith("tables "):
            pos += 1
        summary = sharp.inspect(part, rows, args, log[pos:-1])
        assert summary == log[-1]
        print(summary)

    # The gates in order are the original goals, except for the selected
    # replacements in sharp.py, center.py, and the first BB gate above.
    original = {p["name"]: p for p in center.read("wide")}
    assert original.keys() == GOALS.keys()
    for name, (triple, gates) in GOALS.items():
        p = original[name]
        g = [r["max"] for r in p["gates"]]
        diff = p["max"] + sum(g) - 360647
        selected = sharp.selected[name]
        for i, j in enumerate(selected):
            g[j] -= (diff+i)//len(selected)
        if name == "BB":
            assert g == [22755, 36781]
            g[0] -= 86
            g[1] -= 140
            assert triple == 360446-g[0]-86-g[1]
        assert tuple(g) == gates and triple + sum(g) == 360360
        print(name, "truth", triple, "gates", *g, "total", triple+sum(g))

    U = Fraction(360360, 7200000)
    assert U == Fraction(1001, 20000)
    assert max(Fraction(216000, 4320000), center.old["trio"], center.old["regular"],
               Fraction(503818410302543, 10066329600000000)) < U
    assert Fraction(5014534687, 10**11)-U > Fraction(95346, 10**9)
    print("PASS recorded goals and exact aggregation. Four-true-null upper", U)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    os.environ["OMP_NUM_THREADS"] = "1"
    if len(sys.argv) != 2 or sys.argv[1] not in ("a", "b", "gate", "audit"):
        raise SystemExit("Choose a, b, gate or audit")
    if sys.argv[1] == "audit":
        audit()
    else:
        run(sys.argv[1])
