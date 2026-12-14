"""Run the v1.2.0 checks from a checkout or an unpacked source archive.

All arithmetic jobs run in separate Python processes. Without flags this
includes both grids, the two older level sweeps and the exact 5% replay.
"""

import argparse
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
OLD = HERE.parent / "research" / "next" / "five"
AD = HERE.parent / "advances"
# Key, script relative to this directory, optional arguments
FULL = [
    ("five-range-fine", "refine.py", "range"),
    ("prices-fine", "refine.py", "four"),
    ("five-fine", "refine.py", "five"),
    ("five-range", "check_five_range.py"),
    ("prices", "check_prices.py"),
    ("five", "check_five.py"),
    ("small-43-fine", "check_small.py", "43", "--fine"),
    ("small-43", "check_small.py", "43"),
    ("small-20-fine", "check_small.py", "20", "--fine"),
    ("small-20", "check_small.py", "20"),
    ("two-sided-203-fine", "check_203.py", "--fine"),
    ("two-sided-203", "check_203.py"),
    ("three-finite", OLD / "finite.py"),
    ("three-tail", OLD / "tail.py"),
    ("three", "check_three.py"),
    ("six-band", "check_six_band.py"),
    ("four", "check_four.py"),
    ("six-null", "check_six_null.py"),
    ("six-three", "check_six_three.py"),
    ("folded", "check_folded.py"),
    ("cells", "check_cells.py"),
    ("shift-27", "check_27.py"),
    ("five-null", AD / "check_five_null.py"),
]
QUICK = FULL[-7:] + [
    ("", "check_prices.py", "--quick"),
    ("", "check_five.py", "--quick"),
    ("", "check_five_range.py", "--quick"),
]


def execute(item):
    key, script, *argv = item
    src = (HERE / script).resolve()
    env = dict(
        os.environ,
        PYTHONDONTWRITEBYTECODE="1",
        PYTHONUTF8="1",
        OPENBLAS_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
    )
    label = " ".join((src.relative_to(HERE.parent).as_posix(), *argv))
    print("Running", label, flush=True)
    result = subprocess.run(
        [sys.executable, "-B", str(src), *argv],
        env=env,
        cwd=src.parent,
        text=True,
        encoding="utf-8",
        stdout=subprocess.PIPE,
        check=True,
    )
    lines = result.stdout.splitlines()
    statuses = [s for s in lines if s.startswith("PASS")]
    if not statuses:
        raise RuntimeError("Missing success report in " + label)
    if key:
        reference = (AD if key == "five-null" else HERE) / "logs" / (key + ".txt")
        expected = [
            s for s in reference.read_text("utf-8").splitlines() if s.startswith("PASS")
        ]
        if statuses != expected:
            raise RuntimeError("Changed pass statements in " + label)
    print("Checked", label, "|", statuses[-1], flush=True)
    return len(lines)


def main():
    if not __debug__ or os.environ.get("PYTHONOPTIMIZE"):
        raise SystemExit("Enable assertions.")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--quick", action="store_true", help="skip long continuous checks and the C++ jobs"
    )
    p.add_argument("--jobs", type=int, default=1, help="number of concurrent subprocesses")
    args = p.parse_args()
    if args.jobs < 1:
        p.error("jobs must be positive")
    tasks = QUICK if args.quick else FULL
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        lines = sum(pool.map(execute, tasks))
    print(
        "PASS",
        len(tasks),
        "checks,",
        lines,
        "output lines.",
        "Quick subset only." if args.quick else "Full v1.2.0 calculation suite.",
    )


if __name__ == "__main__":
    main()
