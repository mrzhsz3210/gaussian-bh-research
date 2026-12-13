"""Rebuild and verify the four parts. Run with python-flint, numpy and g++."""
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import os
import subprocess
import sys
import tempfile

root = Path(__file__).resolve().parent
os.environ.setdefault('OMP_NUM_THREADS', '9')


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def run(cmd, cwd):
    print("Running", Path(cmd[0]).name, *cmd[1:], flush=True)
    return subprocess.run(cmd, cwd=cwd, check=True, stdout=subprocess.PIPE,
                          text=True).stdout


def check_middle(output):
    rows = [line.split() for line in output.splitlines() if line.startswith("OK ")]
    q, count, depths = F(4,7), 0, Counter()
    require(len(rows) == 121 and "FAILED" not in output, "missing levels")
    for index, row in enumerate(rows, 1):
        left = max(F(1,20), F(49,50)*q)
        require(int(row[1]) == index and abs(F(row[2])-left) < F(1,10**14)
                and abs(F(row[3])-q) < F(1,10**14) and left < q, row)
        depths[int(row[6])] += 1
        count += int(row[5])
        q = left
    require(q == F(1,20), "left endpoint")
    print("PASS middle:", len(rows), "levels,", count, "tested cells,", dict(depths), flush=True)


def verify():
    with tempfile.TemporaryDirectory() as tmp:
        run([sys.executable, '-B', str(root/'make_inputs.py')], tmp)
        exe = str(Path(tmp)/'sweep.exe')
        run(['g++', '-std=c++17', '-O3', '-fopenmp', '-ffp-contract=off',
             str(root/'sweep.cpp'), '-o', exe], tmp)
        log = run([exe], tmp)
        check_middle(log)
        if '--logs' in sys.argv:
            (root/'sweep.txt').write_text(log, encoding='ascii')
    for program, log in [('theory/certify_pair.py','theory/pair_result.txt'),
                         ('tail/certify_scaled.py','tail/scaled_result.txt'),
                         ('../certify_high.py','high_result.txt'),
                         ('theory/certify_range.py','theory/range_result.txt')]:
        result = run([sys.executable, '-B', str(root/program)], root)
        require('PASS' in result, program)
        print(*[line for line in result.splitlines() if 'PASS' in line], flush=True)
        if '--logs' in sys.argv:
            (root/log).write_text(result, encoding='utf8')
    print('PASS all intervals')


if __name__ == '__main__':
    verify()
