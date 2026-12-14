"""Reproduce the advance certificates. Run without -O. No third-party attachments needed."""
import argparse
import os
from pathlib import Path
from shutil import copytree, ignore_patterns
from subprocess import check_output
import sys
from tempfile import TemporaryDirectory

here = Path(__file__).resolve().parent
parser = argparse.ArgumentParser()
parser.add_argument('--full', action='store_true', help='also regenerate all continuous certificates added in this edition')
parser.add_argument('--five',action='store_true',help='only the new five-dimensional q=.05 numerical certificates for four true nulls')
parser.add_argument('--lean', help='absolute path to Lean 4.36.0')
parser.add_argument('--skip-lean', action='store_true', help='skip the Lean checks')
args = parser.parse_args()
if not __debug__ or os.environ.get('PYTHONOPTIMIZE'):
    raise RuntimeError('Enable assertions and unset PYTHONOPTIMIZE')
env = dict(os.environ, PYTHONUTF8='1')
env.setdefault('OMP_NUM_THREADS','4')
py = [sys.executable, '-B']

def run(folder, cmd, log=None, unordered=False, data=None):
    output = check_output(cmd, cwd=folder, env=env, encoding='utf-8',input=data)
    if log:
        expected = (folder/log).read_text(encoding='utf-8-sig')
        def lines(s):
            a = s.strip().splitlines()
            if log == 'lean.txt':
                # Architecture and release metadata depend on the host.
                a = [x for x in a if not x.startswith('Lean (version')]
            return sorted(a) if unordered else a
        if lines(output) != lines(expected):
            raise ValueError(f'{folder.name}/{log} differs\n{output[:1000]}')
    print('PASS',folder.parent.name+'/'+folder.name,cmd[2] if cmd[:2]==py else Path(cmd[0]).name,flush=True)

def full(five_only=False):
    with TemporaryDirectory() as temp:
        root = Path(temp)/'advance'
        for key in ['one','mid','price','six','gate','close','bridge','star','thin','seven32']:
            copytree(here/key,root/key,ignore=ignore_patterns('*.bin','*.exe','__pycache__'))
        cpp = ['g++','-std=c++17','-O3','-ftrapv','-fopenmp']
        for key in (['price'] if five_only else ['price','mid','mid/six']):
            f = root/key
            if key == 'mid/six':
                run(f, cpp+['tail.cpp','-o','tail.exe'])
                run(f, py+['tail.py'],'tail.txt')
            run(f, py+['tables.py'],None if key=='price' else 'inputs.txt')
            if five_only:continue
            run(f, cpp+['verify.cpp','-o','verify.exe'])
            run(f, [str(f/'verify.exe')],'certificate.txt',True)
            run(f, py+['audit.py'],'audit.txt')
        if not five_only:
            run(root/'six',py+['radial.py'],'radial.txt')
        run(here/'bridge',py+['lower.py'],'lower.txt')
        for key,script,log in [('bridge','check','all'),('close/dual','verify_dual','log')]:
            run(root/key,py+[script+'.py'],log+'.txt')
        run(root/'star',py+['check.py','2'],'log2.txt')
        if not five_only:run(root/'star',py+['check.py','1'],'log1.txt')
        f=root/'thin'
        run(f,py+['check.py'],'check.txt')
        run(f,py+['build.py'])
        run(f,cpp+['verify.cpp','-o','verify.exe'])
        for mode in ['00','10','11','12']:
            run(f,[str(f/'verify.exe')],'v'+mode+'.txt',data=' '.join(mode)+'\n')
        run(f,py+['audit.py'],'audit.txt')
        f=root/'seven32'
        (f/'inputs.bin').write_bytes((root/'price/inputs.bin').read_bytes())
        run(f,py+['check.py','triple'])
        run(f,cpp+['verify.cpp','-o','verify.exe'])
        run(f,[str(f/'verify.exe')],'certificate.txt')
        for script in ['audit','gate','join']:
            run(f,py+['check.py',script],script+'.txt')
        run(root/'close',py+['validate.py'],'log.txt')
        run(root/'close/mixed',py+['check.py'],'log.txt')
        run(root/'bridge',py+['audit.py'],'audit.txt')

if __name__=='__main__':
    if args.five and not args.full:
        full(True)
        print('K=5 four-truth numerical checks passed')
        sys.exit()
    if args.full:
        full()
    tests = {
        'rank2':'verify margin limit cross',
        'one':'join',
        'bridge':'lower audit summary',
        'strong':'verify',
        'smooth':'verify',
        'gate':'verify',
        'critical':'seven six_boundary split same3 one4 paired4 diameter mixed triple wide4 scan',
        'six':'check',
        'many':'check audit',
    }
    for key,names in tests.items():
        for name in names.split():
            run(here/key,py+[name+'.py'],name+'.txt')
    run(here/'smallrep',py+['verify.py'],'proof.txt')
    if not args.skip_lean:
        for key,script in [('rank2','check'),('critical','check_lean'),('replicate','check'),('bridge','check_lean')]:
            run(here/key,py+[script+'.py']+([args.lean] if args.lean else []),'lean.txt')
    print('All selected checks passed')
