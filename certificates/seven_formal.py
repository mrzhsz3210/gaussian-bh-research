"""Run the kernel check of the 800 finite symmetric cases in isolation."""
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory


def main():
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    lean = shutil.which(sys.argv[1] if len(sys.argv) == 2 else "lean")
    if not lean:
        raise SystemExit("Supply Lean 4.36.0")
    lean = str(Path(lean).resolve())
    root = Path(__file__).resolve().parent
    with TemporaryDirectory() as temp:
        path = Path(temp)
        env = dict(os.environ, LEAN_PATH=str(path.resolve()))
        shutil.copyfile(root/"next/lean/lean-toolchain", path/"lean-toolchain")
        result = subprocess.check_output([lean, "--version"], cwd=path, env=env, encoding="utf8")
        assert "4.36.0" in result
        for source in [root/"next/lean/BH.lean", root/"SevenSym.lean"]:
            shutil.copyfile(source, path/source.name)
            job = subprocess.run([lean, "-o", source.stem+".olean", source.name], cwd=path,
                                 encoding="utf8", env=env, stdout=-1, stderr=subprocess.STDOUT)
            if job.returncode or any(s in job.stdout for s in ["warning:", "error:", "sorryAx"]):
                raise RuntimeError(job.stdout)
        report = "'BH.SymmetricSeven.price_bound' does not depend on any axioms"
        assert report in job.stdout, job.stdout
        print(report)
        print("PASS Lean 4.36.0 kernel, 10 x 10 x 8 finite cases only")


if __name__ == "__main__":
    main()

