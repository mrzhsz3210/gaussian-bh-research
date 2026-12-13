"""Check the mathematical certificates in this package, without executing third-party archive code."""

import os
import sys
import time
from pathlib import Path
from subprocess import run

HERE = Path(__file__).resolve().parent
tasks = [
    "extension/verify_seven.py",
    "extension/direct_seven.py",
    "extension/verify_margin.py",
    "audit/four_extra.py",
    "extension/compare_six.py",
    "extension/verify_blocks.py",
    "extension/verify_rank.py",
    "extension/verify_high.py",
    "extension/verify_gates.py",
    "extension/verify_low.py",
    "extension/second_high.py",
]
env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", OPENBLAS_NUM_THREADS="1", PYTHONUTF8="1")
start = time.monotonic()
if __name__ == "__main__":
    if sys.argv[1:] == ["--seven"]:
        tasks = tasks[:3]
    elif sys.argv[1:] == ["--dense"]:
        run(
            [
                sys.executable,
                "-B",
                "-c",
                "from verify_low import DELTA, run\nfor k,n in DELTA: run(k,n,80,8192)",
            ],
            cwd=HERE / "extension",
            env=env,
            check=True,
        )
        print("PASS denser small-level verification.")
        raise SystemExit(0)
    elif sys.argv[1:]:
        raise SystemExit(
            "Use --seven for the counterexample, --dense for the finer small-q grid, or no argument for all main checks."
        )
    for program in tasks:
        print("\n=== " + program + " ===", flush=True)
        run([sys.executable, "-B", str(HERE / program)], cwd=HERE, env=env, check=True)
    print("PASS", len(tasks), "programs. Elapsed seconds", round(time.monotonic() - start, 2))
