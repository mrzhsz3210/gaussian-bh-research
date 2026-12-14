"""Compile Critical.lean in a temporary folder with the project's Lean 4.36."""
import os
import shutil
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

here = Path(__file__).resolve().parent
base = here.parents[1] / "next"
local = base / "tools/lean-4.36.0-windows/bin/lean.exe"
lean = sys.argv[1] if len(sys.argv) > 1 else str(local) if local.exists() else "lean"

with TemporaryDirectory() as folder:
    work = Path(folder)
    shutil.copy(base / "lean/lean-toolchain", work)

    def run(*args):
        output = subprocess.run([lean, *args], cwd=work, env=dict(os.environ, LEAN_PATH=folder),
                                text=True, stdout=subprocess.PIPE, encoding="utf8")
        print(output.stdout, end="")
        output.check_returncode()
        if any(s in output.stdout for s in ("warning:", "sorryAx", "error:")):
            raise RuntimeError(output.stdout)
        return output.stdout

    if "4.36.0" not in run("--version"):
        raise RuntimeError("Lean version")
    for src in [base / "lean/BH.lean", here / "Critical.lean"]:
        shutil.copy(src, work)
        result = run("-o", src.stem + ".olean", src.name)
    for theorem in ("seven", "six"):
        if f"'BH.Critical.{theorem}' does not depend on any axioms" not in result:
            raise RuntimeError(result)
