"""Rebuild selected published checks on a disposable copy of this archive."""
from argparse import ArgumentParser
from pathlib import Path
from tempfile import TemporaryDirectory
import hashlib, os, shutil, subprocess, sys

root = Path(__file__).resolve().parent.parent
def run(where, *args):
    print('Running', where.relative_to(copy), *args, flush=True)
    subprocess.run(args, cwd=where, check=True)

def tests(sub, names):
    for name in names:
        run(copy/'night'/sub, sys.executable, '-B', '-u', *name.split())

def lean_tests(lean):
    for script in ['lean_caps.py','lean_planar.py']:
        run(copy/'night/audit', sys.executable, '-B', script, lean)
    for name in ['low/Transport','mid/Reduction','audit/Family','audit/Phase']:
        source = copy/'night'/(name+'.lean')
        proc = subprocess.run([lean,'-j1',source.name], cwd=source.parent,
                              stdout=-1, stderr=-2, encoding='utf8', check=True)
        log = source.with_name({'low/Transport':'lean.txt','mid/Reduction':'lean.log'}.get(name,source.stem+'.log'))
        observed = proc.stdout.strip().splitlines()
        expected = log.read_text(encoding='utf-8-sig').strip().splitlines()
        if expected[0].startswith('Lean (version'):
            expected = expected[1:]
        if observed != expected:
            print(proc.stdout)
            raise RuntimeError('Lean output differs for '+name)
        print('PASS Lean',name,len(observed),'lines',flush=True)

if __name__ == '__main__':
    if not __debug__ or os.getenv('PYTHONOPTIMIZE'):
        raise RuntimeError('Keep Python assertions enabled')
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--lean', metavar='LEAN', help='Lean 4.36.0 executable')
    parser.add_argument('--six', action='store_true', help='rebuild the full six-dimensional cluster chain')
    parser.add_argument('--five', action='store_true', help='also recompute continuous bounds in low, mid and top')
    opt = parser.parse_args()
    if opt.lean:
        lean = shutil.which(opt.lean)
        if not lean: raise FileNotFoundError(opt.lean)
        lean = str(Path(lean).resolve())
    os.environ.update(PYTHONUTF8='1', OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='2')
    with TemporaryDirectory() as d:
        copy = Path(d)
        lines = (root/'source-files.sha256').read_text(encoding='utf8').splitlines()
        for line in lines:
            sha,name = line.split('  ',1)
            path = (root/name).resolve()
            assert path.is_relative_to(root) and (copy/name).resolve().is_relative_to(copy)
            data = path.read_bytes()
            assert hashlib.sha256(data).hexdigest()==sha, name
            (copy/name).parent.mkdir(parents=True,exist_ok=True)
            (copy/name).write_bytes(data)
        print('PASS SHA-256',len(lines),'files',flush=True)
        tests('low',['prove.py' if opt.five else 'prove.py --summary','labelled.py'])
        if opt.five:tests('low',['direct.py'])
        if opt.five:
            run(copy/'night/mid','g++','-O3','-std=c++17','-ftrapv','-fopenmp','turbo.cpp','-o',
                'turbo.exe' if os.name=='nt' else 'turbo')
        tests('mid',['verify_sectors.py '+('run' if opt.five else 'audit')])
        tests('audit',['middle.py','planar.py','constant.py','grid.py'])
        tests('finite6/top',['audit.py 5 6 7'])
        if opt.five:tests('finite6/top',['certify.py 5','certify.py 6','certify.py 7'])
        tests('finite6/mixed/separated',['audit.py'])
        tests('finite6/duo',['verify.py','optimal.py'])
        tests('finite6/duoplus',['check.py'])
        tests('finite6/trio',['verify_trio.py'])
        tests('finite6/regular',['audit.py'])
        if opt.lean:lean_tests(lean)
        if opt.six:
            tests('six',[x+'.py' for x in 'verify repeats independent spectrum excess leaves radial'.split()])
            tests('paths',[x+'.py' for x in 'verify_paths after check_asym intersect paired_check pair_grid xcheck xgrid final3'.split()])
            tests('six',['second.py','crossbridge.py'])
            tests('audit',['grid.py'])
    print('PASS selected checks. Earlier stages have their own verifiers.')



