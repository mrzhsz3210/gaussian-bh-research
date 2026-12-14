"""Reproduce the two-pair checks. Use --quick for the finite audit only."""

import argparse
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
TASKS = [
    ("audit", "audit.py"),
    ("band", "paired6.py", "--verbose"),
    ("initial", "initial.py"),
    ("middle", "middle.py", "--verbose"),
    ("band-fine", "paired6.py", "--fine", "--parts", "2", "--verbose"),
    ("initial-fine", "initial.py", "--fine"),
    ("middle-fine", "middle.py", "--fine", "--verbose"),
]


def main():
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("--quick", action="store_true")
    opt = args.parse_args()
    if not __debug__ or os.environ.get("PYTHONOPTIMIZE"):
        raise SystemExit("Enable assertions.")
    tasks = TASKS[:1] if opt.quick else TASKS
    for key, *argv in tasks:
        print("Checking", key, flush=True)
        result = subprocess.run(
            [sys.executable, "-B", *argv],
            cwd=HERE,
            check=True,
            env=dict(
                os.environ,
                PYTHONDONTWRITEBYTECODE="1",
                PYTHONUTF8="1",
                OPENBLAS_NUM_THREADS="1",
            ),
            text=True,
            encoding="utf8",
            stdout=subprocess.PIPE,
        )

        def checks(t):
            return [v for v in t.splitlines() if v.startswith("PASS")]

        marker = checks(result.stdout)
        if not marker or marker != checks(
            (HERE / "logs" / (key + ".txt")).read_text("utf8")
        ):
            raise RuntimeError("Unexpected pass statements for " + key)
        print("Verified", key, marker[-1], flush=True)
    print(
        "PASS",
        len(tasks),
        "pair checks.",
        "Finite audit only."
        if opt.quick
        else "Full suite. See the analytical arguments and separate global-null check.",
    )


if __name__ == "__main__":
    main()
