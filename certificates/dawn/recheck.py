"""Replay the dawn supplement on a disposable copy. See audit/verification.md."""
import argparse
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time

root = Path(__file__).resolve().parents[1]

def prepare(copy):
    entries = (root/'source-files.sha256').read_text(encoding='utf-8-sig').splitlines()
    for entry in entries:
        digest, name = entry.split('  ', 1)
        src = (root/name).resolve()
        dest = (copy/name).resolve()
        assert src.is_relative_to(root) and dest.is_relative_to(copy)
        data = src.read_bytes()
        assert hashlib.sha256(data).hexdigest() == digest, name
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(data)
    print('PASS public mathematical extract', len(entries), flush=True)

def check(where, command, compare=None):
    start = time.monotonic()
    print('RUN', where, command, flush=True)
    here = copy/where
    args = command.split() if isinstance(command,str) else command
    p = subprocess.run([sys.executable, '-B', '-u', *args], cwd=here,
                       stdout=-1, stderr=-2, encoding='utf8')
    lines = p.stdout.strip().splitlines()
    if p.returncode:
        print(p.stdout)
        p.check_returncode()
    if compare:
        ref = (here/compare).read_text(encoding='utf-8-sig').strip().splitlines()
        if lines != ref:
            first = next((i for i,(a,b) in enumerate(zip(lines,ref)) if a != b),min(len(lines),len(ref)))
            raise RuntimeError(f'{compare}, line {first+1}: {lines[first:first+1]} vs {ref[first:first+1]}')
    print('OK',len(lines),'lines', 'matched' if compare else 'exit 0',
          round(time.monotonic()-start,1),'s',lines[-1][:180] if lines else '',flush=True)

def scripts(folder, names):
    for key in names.split(','):
        name,*args = key.split()
        check('dawn/'+folder,' '.join([name+'.py',*args]))

def main_checks():
    check('.', '-m unittest -v test_search')
    scripts('n4','audit, sharp audit, sharp levels, center audit, levels, loss, lower, transition')
    scripts('n5','replay states, levels, strict levels, stronger levels, change, rate, ranked, dilation, radial')
    scripts('audit','duo, quartet, duorange_check, hermite, slope, jumps, phase, pairlead, pairmax, pairfinite, sixnoise, sixcross')
    scripts('tight','analytic, finite, independent, review, stability, spectral')
    scripts('theory','blocks')
    scripts('search','null_arb, multiple_check')

def continuous():
    for key in ('paired','wide','sharp'):
        for kind in ('gate','triple'):
            cmd = 'sharp.py' if key=='sharp' else 'reproduce.py '+key
            check('dawn/n4',cmd+' '+kind,'logs/'+key+'_'+kind+'.txt')
    for key in ('duogate','duoprice'):
        check('dawn/n4',key+'.py','logs/'+key+'.txt')
    for key in ('paired','a','b','c','gate','audit'):
        check('dawn/n4','center.py '+key,'logs/center_'+key+'.txt')
    for key in ('gate','triple','states'):
        check('dawn/n5','replay.py '+key,key+'.txt')
    for key in ('strict','stronger'):
        for kind in ('grouped','separated','levels'):
            check('dawn/n5',key+'.py '+kind,key+'_'+kind+'.txt')
    check('night/finite6/wide','recheck.py')

def lean_checks(exe):
    lib = copy/'olean'
    lib.mkdir()
    os.environ['LEAN_PATH'] = str(lib)
    for mod in ('BH','Records'):
        subprocess.run([exe,'-j1','-o',str(lib/(mod+'.olean')),mod+'.lean'],
                       cwd=copy/'next/lean',check=True)
    total = 0
    for key,log in [('n4/Four','logs/lean.txt'),('n5/Cover','lean.txt'),
                    ('n5/Conditional','conditional.txt'),('n5/Occupancy','occupancy.txt'),
                    ('theory/Sparse','sparse-lean.txt'),('theory/Ray','Ray.log'),
                    ('shift/Shift','lean.txt'),('audit/TwoSided','TwoSided.log'),
                    ('audit/Contraction','Contraction.log'),('audit/Jumps','jump_lean.txt'),
                    ('bridge/Bridge','Bridge.log'),('tight/Tight','Tight.log')]:
        src = copy/'dawn'/(key+'.lean')
        out = ['-o',str(lib/'Contraction.olean')] if src.stem=='Contraction' else []
        proc = subprocess.run([exe,'-j1',*out,src.name],cwd=src.parent,encoding='utf8',stdout=-1,stderr=-2)
        ref = (src.parent/log).read_text(encoding='utf-8-sig').strip().splitlines()
        obs = proc.stdout.strip().splitlines()
        if proc.returncode or obs != ref or 'sorryAx' in proc.stdout:
            raise RuntimeError(key+'\n'+proc.stdout)
        count = sum('axiom' in x for x in obs)
        total += count
        print('PASS Lean',key,count,flush=True)
    print('PASS Lean total',total,flush=True)

if __name__ == '__main__':
    if not __debug__ or os.getenv('PYTHONOPTIMIZE'):
        raise RuntimeError('Enable Python assertions')
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ('only-hash','center','high','extra','two','shift','tight'):
        parser.add_argument('--'+key,action='store_true')
    parser.add_argument('--lean',metavar='PATH')
    parser.add_argument('--tables',metavar='PATH')
    args = parser.parse_args()
    os.environ.update(PYTHONUTF8='1', OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1')
    with tempfile.TemporaryDirectory() as tmp:
        copy = Path(tmp).resolve()
        prepare(copy)
        if args.only_hash:
            sys.exit(0)
        if args.lean:
            lean = shutil.which(args.lean)
            if not lean: raise FileNotFoundError(args.lean)
            lean_checks(str(Path(lean).resolve()))
        if not any(vars(args).values()):
            main_checks()
        if args.tight:
            check('dawn/tight','review.py --full')
        if args.tables:
            exe = shutil.which(args.tables)
            if not exe: raise FileNotFoundError(args.tables)
            check('dawn/tight',['tables.py', str(Path(exe).resolve())])
        if args.high:
            scripts('high','extend, replay')
        if args.extra:
            scripts('n4','prior')
            scripts('search','single, cluster, near22, far22, recheck_null')
            check('dawn/audit','duorange.py','duorange.log')
            check('dawn/audit','duotiny.py','duotiny.log')
            scripts('audit','obtuse')
            scripts('n5','projected, cone')
        if args.two:
            scripts('twoside','weak, triangles, triangles --uniform, path, contract, three')
            scripts('audit','weak_all, contract_all')
            scripts('mixed4','mixed, repeated, audit')
            scripts('mix4','mixed, repeated')
            scripts('bridge','check, verify')
        if args.shift:
            scripts('shift','finite, one, audit, two, explicit')
            scripts('window','lower, large, middle, single')
        if args.center:
            continuous()
    print('PASS selected checks')
