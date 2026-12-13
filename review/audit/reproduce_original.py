"""Optional: execute the exact reviewed package from a temporary copy, using g++.
Inspect the caller's own archive before use. Only the matching ZIP is accepted.
"""

import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from zipfile import ZipFile

from check_original import run as validate


def main(path):
    validate(path)
    if not shutil.which("g++"):
        raise SystemExit(
            "This optional rerun requires g++ with OpenMP. The extension checks need no compiler."
        )
    env = dict(
        os.environ,
        PYTHONDONTWRITEBYTECODE="1",
        PYTHONUTF8="1",
        OPENBLAS_NUM_THREADS="1",
        OMP_NUM_THREADS="6",
    )
    with tempfile.TemporaryDirectory() as tmp:
        cwd = Path(tmp).resolve()
        with ZipFile(path) as zf:
            for name in zf.namelist():
                target = (cwd / name).resolve()
                if cwd not in target.parents:
                    raise ValueError(name)
                target.parent.mkdir(parents=True, exist_ok=True)
                target.write_bytes(zf.read(name))
        src = cwd / "BH4"

        def call(*args, where=src, expected=None):
            proc = subprocess.run(
                args,
                cwd=where,
                env=env,
                check=True,
                stdout=subprocess.PIPE,
                text=True,
                encoding="utf8",
            )
            log = proc.stdout
            if expected:
                reference = (src / expected).read_text(encoding="utf8")
                if log.splitlines() != reference.splitlines():
                    raise ArithmeticError("Different output: " + expected)
                print("MATCH", expected, flush=True)
            else:
                print(log, flush=True)
            return log

        def py(script, where=src, expected=None):
            return call(sys.executable, "-B", script, where=where, expected=expected)

        log = py("round2/verify_all.py")
        if "PASS all intervals" not in log:
            raise ArithmeticError("Incomplete")
        for p, f in [
            ("rank_one.py", "results/rank_one.txt"),
            ("check_constants.py", "results/constants.txt"),
            ("round2/tail/check_tail.py", "round2/tail/constants.txt"),
            ("check_examples.py", "results/examples.txt"),
        ]:
            py(p, expected=f)
        py("test_search.py")
        base = src / "round2"
        py("make_inputs.py", where=base)
        py("mid/audit.py", where=base)
        code = (base / "sweep.cpp").read_text(encoding="utf8")
        changed = code.replace("err=6e-5, pad=1e-12", "err=8e-5, pad=2e-12").replace("1e-7", "2e-7")
        if changed == code:
            raise ArithmeticError("No guard band change")
        (base / "stress.cpp").write_text(changed, encoding="utf8")
        exe = str(base / "stress.exe")
        call(
            "g++",
            "-std=c++17",
            "-O2",
            "-D_GLIBCXX_ASSERTIONS",
            "-fopenmp",
            "-ffp-contract=off",
            "-fno-tree-vectorize",
            "stress.cpp",
            "-o",
            exe,
            where=base,
        )
        log = subprocess.run(
            [exe], cwd=base, env=env, check=True, stdout=subprocess.PIPE, text=True
        ).stdout
        (base / "stress.log").write_text(log, encoding="ascii")
        print("Stress check", flush=True)
        call(
            sys.executable,
            "-B",
            "-c",
            "import verify_all as v; v.check_middle(open('stress.log',encoding='ascii').read())",
            where=base,
        )
    print("PASS optional original rerun.")


if __name__ == "__main__":
    main(sys.argv[1])
