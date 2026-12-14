"""Public replay for the December 14 Gaussian BH calculations.

Run without -O and with a verified copy of the release. See audit.md for
the meaning of each group. Long rebuilds need a C++17 compiler with OpenMP.
"""
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import hashlib
import os
import shutil
import subprocess
import sys

ORIGINAL = Path(__file__).resolve().parent
PY = [sys.executable, "-B", "-u"]
CC = ["g++", "-O3", "-std=c++17", "-ftrapv"]
WORK = None


def checked_inputs():
    names = set()
    for line in (ORIGINAL/"source-files.sha256").read_text(encoding="utf8").splitlines():
        expected, name = line.split("  ", 1)
        p = (ORIGINAL/name).resolve()
        assert ORIGINAL in p.parents and p not in names
        assert hashlib.sha256(p.read_bytes()).hexdigest() == expected, name
        names.add(p)
    assert len(names) == 1094
    print("PASS selected source file hashes", len(names), flush=True)


def run(folder, args, compare=None, unordered=False):
    path = WORK/folder
    print("Run", folder, *(Path(x).name if Path(x).is_absolute() else x for x in args), flush=True)
    if not compare:
        subprocess.run(args, cwd=path, check=True)
        return
    cmd = subprocess.run(args, cwd=path, check=True, stdout=-1, encoding="utf8")
    observed = cmd.stdout.strip().splitlines()
    expected = (path/compare).read_text(encoding="utf-8-sig").strip().splitlines()
    if unordered:
        observed.sort()
        expected.sort()
    if not expected or observed != expected:
        first = next((i for i, (u, v) in enumerate(zip(observed, expected)) if u != v),
                     min(len(expected), len(observed)))
        raise RuntimeError(f"{compare} line {first+1}, {observed[first:first+1]} vs {expected[first:first+1]}")
    print("PASS", compare, len(observed), "lines", observed[-1][:135], flush=True)


def py(folder, script, compare=None):
    run(folder, PY + script.split(), compare)


def mid_three(six):
    folder = "advance/mid" + ("/six" if six else "")
    if six:
        run(folder, CC + ["tail.cpp", "-o", "tail.exe"])
        py(folder, "tail.py", "tail.txt")
    py(folder, "tables.py", "inputs.txt")
    run(folder, CC + ["-fopenmp", "verify.cpp", "-o", "verify.exe"])
    run(folder, [str(WORK/folder/"verify.exe")], "certificate.txt", True)
    py(folder, "audit.py", "audit.txt")


def four_five():
    f = "night/low"
    py(f, "prove.py")
    assert (WORK/f/"run/checked.txt").read_text(encoding="ascii").splitlines() == (
        WORK/f/"caps.txt").read_text(encoding="ascii").splitlines()
    print("PASS 1260 regenerated rows", flush=True)
    py(f, "labelled.py")
    py(f, "direct.py")
    f = "night/mid"
    run(f, CC + ["-fopenmp", "turbo.cpp", "-o", "turbo.exe" if os.name=="nt" else "turbo"])
    py(f, "verify_sectors.py run", "audit.log")
    py("night/audit", "middle.py", "middle.txt")
    py("night/finite6/top", "certify.py 5")


def perform(group, lean):
    if group == "quick":
        for script, log in [("labels", "labels"), ("loss_labels", "loss-labels"),
                            ("rectangles", "rectangles"), ("smooth_six", "smooth"),
                            ("three_band", "three-band")]:
            py(".", script+".py", "logs/"+log+".txt")
        py(".", "sharpen.py audit", "logs/sharpen-audit.txt")
        py(".", "wider.py")
    elif group == "fine":
        py(".", "wider.py --fine")
    elif group == "four":
        py("dawn/tight", "independent.py", "independent.log")
        py(".", "dawn/recheck.py --tight")
    elif group == "tables":
        run("dawn/tight", PY + ["tables.py", lean], "../../logs/tables.txt")
    elif group == "five-three":
        for item in ["tail", "finite"]:
            py("next/five", item+".py", item+".txt")
        mid_three(False)
    elif group == "five-four":
        four_five()
    elif group in ("gaps", "gaps-fine"):
        if group == "gaps":
            py(".", "plateau_gap.py", "logs/plateau-gap.txt")
        for task in ("transfer", "lift"):
            suffix = " --fine" if group == "gaps-fine" else ""
            record = "-fine" if suffix else ""
            py(".", "five_"+task+".py"+suffix, "logs/five-"+task+record+".txt")
    elif group == "gaps-three":
        py(".", "five_three.py", "logs/five-three.txt")
    elif group == "gaps-top":
        py(".", "five_top.py", "logs/five-top.txt")
    elif group == "seven":
        py(".", "seven_sym.py", "logs/seven-sym.txt")
        py(".", "seven_sym.py --fine", "logs/seven-sym-fine.txt")
        py(".", "seven_check.py", "logs/seven-check.txt")
        py(".", "seven_limit.py", "logs/seven-limit.txt")
    elif group == "seven-lean":
        run(".", PY+["seven_formal.py", lean], "logs/seven-formal.txt")
    elif group == "six-three":
        mid_three(True)
    elif group == "center":
        py(".", "dawn/recheck.py --center")
    elif group == "sharpen":
        for part in ("a", "b", "gate", "audit"):
            py(".", "sharpen.py "+part, "logs/sharpen-"+part+".txt")
    elif group == "control":
        py(".", "control.py")
    elif group == "high":
        for k in [6, 7]:
            py("night/finite6/top", "certify.py "+str(k))
        py(".", "dawn/recheck.py --high")
    elif group == "lean":
        run("next/lean", PY + ["check_lean.py", lean])
        for name in ("dawn", "night", "advance"):
            run(".", PY + [name+"/recheck.py", "--lean", lean])
    elif group == "small":
        py(".", "night/recheck.py --six")
    elif group == "two":
        py(".", "dawn/recheck.py --two")
        py("dawn/bridge", "verify.py", "verify.log")
    elif group == "shift":
        py(".", "dawn/recheck.py --shift")
    elif group == "base":
        py(".", "dawn/recheck.py")
    elif group == "extra":
        py(".", "dawn/recheck.py --extra")
    elif group == "records":
        py(".", "night/recheck.py")
        py(".", "advance/recheck.py --skip-lean")
    else:
        raise ValueError(group)


GROUPS = ("quick", "fine", "base", "records", "four", "tables", "five-three",
          "five-four", "six-three", "center", "sharpen", "control", "high",
          "small", "two", "shift", "extra", "lean", "gaps", "gaps-fine",
          "gaps-three", "gaps-top", "seven", "seven-lean")


def main():
    global WORK
    if not __debug__ or os.environ.get("PYTHONOPTIMIZE"):
        raise SystemExit("Run without -O and unset PYTHONOPTIMIZE")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("group", nargs="*", help="Default quick. Options " + ", ".join(GROUPS))
    parser.add_argument("--lean", default="lean", help="Lean 4.36.0 executable")
    args = parser.parse_args()
    steps = args.group or ["quick"]
    if set(steps) - set(GROUPS):
        parser.error("Unknown group")
    lean = None
    if "lean" in steps or "tables" in steps or "seven-lean" in steps:
        lean = shutil.which(args.lean)
        if not lean:
            parser.error("Supply --lean with a Lean 4.36.0 executable")
        lean = str(Path(lean).resolve())
    os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", PYTHONUTF8="1",
                      PYTHONHASHSEED="0", PYTHONDONTWRITEBYTECODE="1")
    checked_inputs()
    with TemporaryDirectory() as d:
        WORK = Path(d).resolve()/"certificates"
        if ORIGINAL in WORK.parents:
            raise ValueError("Set TEMP outside the certificates directory")
        shutil.copytree(ORIGINAL, WORK, ignore=shutil.ignore_patterns("__pycache__", "*.exe", "*.bin"))
        (WORK.parent/"bounds").mkdir()
        for name in ("check_six_three.py", "curves.py", "prices-six-three.json"):
            shutil.copyfile(ORIGINAL.parent/"bounds"/name, WORK.parent/"bounds"/name)
        for group in steps:
            perform(group, lean)
            print("Finished", group, flush=True)
    print("PASS requested replay groups only", *steps)


if __name__ == "__main__":
    main()
