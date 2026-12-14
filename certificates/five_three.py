"""A uniform margin for three true nulls among five tests.

Regenerate the published table, lower the integer goals by the rounded-up
needed margin, then use the original continuous kernel. No change of units.
"""
from pathlib import Path
from fractions import Fraction as F
from hashlib import sha256
from tempfile import TemporaryDirectory
import os
import shutil
import subprocess
import sys
import numpy as np

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT/"advance/mid"
DIGEST = "cc2682acb6ed8e17ef029283abc4004d889cb60d271e5b92a91b079d285166b7"


def prepare(data):
    path = data/"inputs.bin"
    assert sha256(path.read_bytes()).hexdigest() == DIGEST
    raw = np.fromfile(path, dtype="<i8")
    A, P, L = 4096, 2**30, 16384
    assert raw[0] == 209
    rows = raw[1+(A+1)+(8*L+1):].reshape(209, -1)
    assert rows.shape[1] == 8+3*(A//2+1)+15*(A+1)
    old = np.loadtxt(SOURCE/"inputs.txt", dtype=np.int64)
    assert np.array_equal(old, rows[:, :2])
    end = 614000
    for count, row in enumerate(rows, 1):
        step = 20 if end >= 400000 else 15 if end >= 290000 else 12 if end >= 180000 else 10
        start = max(50000, end*(1000-step)//1000)
        assert 0 < start < end and 5*start >= 4*end
        h = F(end, 5*10**6)
        assert row[0] == count and abs(F(int(row[2]))-P/h) < 1
        price = max(F(30, 10**6), F(60*end, 10**12))
        charge = P*price/h
        cut = -(-charge.numerator//charge.denominator)
        assert cut-1 < charge <= cut
        row[1] -= cut
        end = start
    assert end == 50000
    raw.tofile(path)
    print("Tighter input sha256", sha256(path.read_bytes()).hexdigest(), flush=True)
    return {int(row[0]): int(row[1]) for row in rows}


def replay(directory):
    for name in ["verify.cpp", "tables.py"]:
        shutil.copyfile(SOURCE/name, directory/name)
    output = subprocess.check_output([sys.executable, "-B", "tables.py"], cwd=directory, text=True)
    assert output.strip().splitlines() == (SOURCE/"inputs.txt").read_text().strip().splitlines()
    goals = prepare(directory)
    exe = directory/"verify.exe"
    subprocess.run(["g++", "-O3", "-std=c++17", "-ftrapv", "-fopenmp", "verify.cpp", "-o", str(exe)],
                   cwd=directory, check=True)
    proc = subprocess.Popen([str(exe)], cwd=directory, text=True, stdout=-1)
    records = []
    for line in proc.stdout:
        parts = line.split()
        if parts[0] != "OK":
            print("Unresolved row", line.strip(), flush=True)
        records.append(parts)
    assert proc.wait() == 0 and len(records) == len(goals)
    boxes = 0
    for i, fields in enumerate(sorted(records, key=lambda row: int(row[1])), 1):
        mark, row, depth, num, target = fields
        assert mark == "OK" and int(row) == i and int(target) == goals[i]
        assert int(depth) in (32, 64, 128, 256, 512) and int(num) >= 2434
        boxes += int(num)
        print(*fields)
    print("PASS all 209 intervals with the extra gap. Boxes", boxes)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    os.environ["OMP_NUM_THREADS"] = "2"
    with TemporaryDirectory() as folder:
        replay(Path(folder).resolve())
