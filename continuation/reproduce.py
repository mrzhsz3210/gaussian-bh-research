"""Reproduce the Gaussian BH continuation in v1.5.0. No network activity.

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
import tempfile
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
    parser.add_argument(
        "--exe", type=Path, help="also rerun all continuous sixtrue jobs (C++20)"
    )
    parser.add_argument("--workers", type=int, default=1, help="processes for --exe")
    args = parser.parse_args()
    if args.workers < 1 or (args.exe and not args.logs):
        parser.error("Use a positive worker count and supply --logs with --exe.")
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
        os.environ,
        PYTHONPATH=str(ROOT),
        PYTHONUTF8="1",
        OPENBLAS_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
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

    def extra(folder, name, script, options=(), output=None):
        label = folder + "-" + name
        print("Running", label, flush=True)
        work = ROOT / folder
        result = subprocess.run(
            [sys.executable, "-B", "-u", script + ".py", *options],
            cwd=work,
            env=env,
            stdout=subprocess.PIPE,
            check=True,
            encoding="utf8",
        )
        if dest:
            with (dest / (label + ".txt")).open(
                "x", encoding="utf8", newline="\n"
            ) as f:
                f.write(result.stdout)
        if result.stdout.strip() != (work / (name + ".txt")).read_text("utf8").strip():
            print(result.stdout)
            raise SystemExit("Reference mismatch for " + label)
        if (
            output is not None
            and (output / "continuous.txt").read_bytes()
            != (work / "continuous.txt").read_bytes()
        ):
            raise SystemExit("Mismatch in the 852 ordered jobs")
        print(
            result.stdout.rstrip()
            if args.verbose
            else result.stdout.rstrip().splitlines()[-1]
        )

    for folder, script, first in [
        ("through70", "incidence", "regular"),
        ("quartets", "verify", "regular"),
        ("sixlimit", "check", "standard"),
    ]:
        if not args.fine:
            extra(folder, first, script)
            total += 1
        if args.fine or args.all:
            extra(folder, "fine", script, ["--fine"])
            total += 1
    extra("through70", "clipped", "tier_exact")
    extra("quartets", "crosscheck", "crosscheck")
    if args.exe:
        out = dest / "sixtrue-inputs"
        extra(
            "sixtrue",
            "full",
            "run",
            [
                "--out",
                str(out),
                "--fine",
                "--exe",
                str(args.exe.resolve(strict=True)),
                "--workers",
                str(args.workers),
            ],
            output=out,
        )
    elif dest:
        extra("sixtrue", "quick", "run", ["--out", str(dest / "sixtrue-inputs")])
    else:
        with tempfile.TemporaryDirectory() as folder:
            extra("sixtrue", "quick", "run", ["--out", str(Path(folder) / "inputs")])
    total += 3
    print(
        "PASS",
        total,
        "verification runs. Analytic reductions require mathematical review.",
    )


if __name__ == "__main__":
    main()
