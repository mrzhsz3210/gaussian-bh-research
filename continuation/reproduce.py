"""Reproduce the unpublished Gaussian BH continuation. No network activity.

Default runs the standard calculations. Use --all to add the second
precision, --fine for just that precision, and --logs NEW_DIRECTORY to
keep stdout as individual files. The checked-in reference logs are never
modified by this launcher.
"""

import argparse
import importlib.metadata
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SCRIPTS = [
    ("three", False),
    ("jumps", False),
    ("blocks", False),
    ("seven_finite", False),
    ("all_dimensions", False),
    ("uniform", True),
    ("bridge", False),
    ("audit", True),
    ("seven_witness", True),
    ("seven_tiny", True),
    ("compare", True),
    ("nonpositive", True),
    ("weak_positive", True),
    ("seven_upper", True),
    ("crossings", True),
    ("two_groups", True),
    ("clusters", True),
    ("turns", True),
    ("families", True),
    ("separated", True),
    ("compression", True),
    ("projection", False),
    ("boundary", True),
    ("energy", True),
    ("pair_floor", True),
    ("recover_check", True),
    ("label_check", False),
    ("bank_check", False),
]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    option = parser.add_mutually_exclusive_group()
    option.add_argument("--all", action="store_true")
    option.add_argument("--fine", action="store_true")
    parser.add_argument("--logs", type=Path, metavar="NEW_DIRECTORY")
    parser.add_argument("--verbose", action="store_true")
    args = parser.parse_args()
    if sys.version_info < (3, 11) or not __debug__:
        raise SystemExit("Use Python 3.11 or higher, without -O.")
    print("Python", sys.version.split()[0])
    for package in ("python-flint", "numpy"):
        try:
            print(package, importlib.metadata.version(package))
        except importlib.metadata.PackageNotFoundError:
            raise SystemExit("Install the packages in requirements.txt before running.")
    dest = args.logs
    if dest:
        dest = dest.resolve()
        dest.mkdir(parents=True, exist_ok=False)
    env = dict(
        os.environ, PYTHONUTF8="1", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1"
    )
    total = 0
    for name, twice in SCRIPTS:
        levels = [False, True] if twice and args.all else [bool(twice and args.fine)]
        for fine in levels:
            label = name.replace("_", "-") + ("-fine" if fine else "")
            opts = ["--fine"] if fine else []
            print("Running", label, flush=True)
            p = subprocess.run(
                [sys.executable, "-B", "-u", str(ROOT / (name + ".py")), *opts],
                cwd=ROOT,
                check=False,
                env=env,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                encoding="utf8",
                errors="replace",
            )
            if dest:
                with (dest / (label + ".txt")).open(
                    "x", encoding="utf8", newline="\n"
                ) as f:
                    f.write(p.stdout)
            if p.returncode or "PASS" not in p.stdout:
                print(p.stdout)
                raise SystemExit("FAILED " + label)
            print(
                p.stdout.rstrip()
                if args.verbose
                else p.stdout.rstrip().splitlines()[-1],
                flush=True,
            )
            total += 1
    print(
        "PASS",
        total,
        "verification runs. Analytic reductions require mathematical review.",
    )


if __name__ == "__main__":
    main()
