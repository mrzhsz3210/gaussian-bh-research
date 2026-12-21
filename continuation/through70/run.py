"""Recheck this supplement from the continuation tree. No output is overwritten."""

import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
if not __debug__:
    raise SystemExit("Run without -O.")
for name, script, args in [
    ("regular", "incidence", []),
    ("fine", "incidence", ["--fine"]),
    ("clipped", "tier_exact", []),
]:
    print("Running", name, flush=True)
    p = subprocess.run(
        [sys.executable, "-B", "-u", script + ".py", *args],
        cwd=HERE,
        env=dict(os.environ, PYTHONPATH=str(HERE.parent), PYTHONUTF8="1"),
        check=True,
        stdout=subprocess.PIPE,
        encoding="utf8",
    )
    if p.stdout.strip() != (HERE / (name + ".txt")).read_text("utf8").strip():
        print(p.stdout)
        raise SystemExit("Mismatch " + name)
    print(p.stdout.strip().splitlines()[-1])
