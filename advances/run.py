"""Run the v1.1.0 checks without running historical packages or writing to the tree."""
from pathlib import Path
import os
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
JOBS = [
    ('advances/check_five_null.py', 'five-null'),
    ('advances/check_six_bins.py', 'six-bins'),
    ('advances/verify_received.py', 'received'),
    ('advances/check_endpoints.py', 'endpoints'),
    ('advances/check_affine.py', 'affine'),
    ('supplement/check_five.py', 'check_five'),
    ('supplement/check_eight.py', 'check_eight'),
    ('supplement/check_seven_monotone.py', 'check_seven_monotone'),
    ('supplement/check_combined.py', 'check_combined'),
    ('supplement/six_crosscheck.py', 'six_crosscheck'),
    ('supplement/seven_crosscheck.py', 'seven_crosscheck'),
    ('supplement/check_endpoint.py', 'check_endpoint'),
    ('supplement/rebuild_middle.py', 'rebuild_middle'),
]


def main():
    if not __debug__ or os.environ.get('PYTHONOPTIMIZE'):
        raise SystemExit('Enable Python assertions.')
    if sys.argv[1:] not in ([], ['--quick']):
        raise SystemExit('Usage: python -B advances/run.py [--quick]')
    jobs = JOBS[:4] if sys.argv[1:] else JOBS
    env = dict(os.environ, PYTHONUTF8='1', PYTHONDONTWRITEBYTECODE='1',
               OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1')
    for file, key in jobs:
        print('Running', file, flush=True)
        process = subprocess.run([sys.executable, '-B', str(ROOT/file)], cwd=ROOT,
                                 env=env, check=True, stdout=subprocess.PIPE,
                                 encoding='utf-8')
        output = process.stdout.strip()
        print(output, flush=True)
        if 'PASS' not in output:
            raise RuntimeError('Missing pass status in '+file)
        if key in ('affine', 'five-null', 'six-bins', 'received', 'endpoints'):
            expected = (HERE/'logs'/(key+'.txt')).read_text(encoding='utf8')
            if [l for l in output.splitlines() if l.startswith('PASS')] != [
                l for l in expected.splitlines() if l.startswith('PASS')]:
                raise RuntimeError('Changed result set in '+file)
    print('PASS', len(jobs), 'update checks. See the notes for the analytic assumptions.')


if __name__ == '__main__':
    main()
