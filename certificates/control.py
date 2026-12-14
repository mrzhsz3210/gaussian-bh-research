"""Rerun the grouped and separated five-null bounds with explicit initializers.

The generated one-row kernel sets nrows=1 and assigns both arrays in
the first loop of pass(). The separated kernel sets nrows from a checked
input. The second builds zero every entry before that loop.
It never edits the received inputs.
"""
from pathlib import Path
import os
import subprocess
import runpy
import sys
from contextlib import redirect_stdout
from io import StringIO

def main():
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    if len(sys.argv) == 1:
        for child in ("replay", "strict", "stronger", "split", "last"):
            subprocess.run([sys.executable, "-B", str(Path(__file__).resolve()), child], check=True)
        return
    assert len(sys.argv) == 2 and sys.argv[1] in ("replay", "strict", "stronger", "split", "last")
    job = sys.argv[1]
    target = Path(__file__).resolve().parent / "dawn/n5"
    os.environ["OMP_NUM_THREADS"] = "1"
    os.chdir(target)
    sys.path.insert(0, str(target))
    import kernels
    source = kernels.triple()
    decl = "I base[F],upper[F],quick[F];"
    assert source.count(decl) == 1 and "nrows=1;" in source
    init = "I base[F]{},upper[F]{},quick[F]{};"
    controlled = source.replace(decl, init)
    split = kernels.source()
    assert split.count(decl) == 1 and "1<=nrows&&nrows<=F" in split
    kernels.triple = lambda: controlled
    kernels.source = lambda: split.replace(decl, init)
    for name, module, arg, recorded in (("replay", "replay", "triple", "triple"),
                                        ("strict", "strict", "grouped", "strict_grouped"),
                                        ("stronger", "stronger", "grouped", "stronger_grouped"),
                                        ("split", "strict", "separated", "strict_separated"),
                                        ("last", "stronger", "separated", "stronger_separated")):
        if name != job:
            continue
        data = StringIO()
        sys.argv = [module+".py", arg]
        print("Start", module, arg, flush=True)
        with redirect_stdout(data):
            runpy.run_path(str(target / sys.argv[0]), run_name="__main__")
        lines = data.getvalue().strip().splitlines()
        expected = (target/(recorded+".txt")).read_text(encoding="utf-8-sig").strip().splitlines()
        assert expected and lines == expected, (module, len(lines), len(expected))
        print("PASS explicitly initialized", module, arg, len(lines), "lines", flush=True)


if __name__ == "__main__":
    main()
