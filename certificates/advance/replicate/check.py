"""Compile BH.lean and Replicate.lean in a clean Lean 4.36.0 search path."""
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import shutil
import subprocess
import sys

here=Path(__file__).resolve().parent
base=here.parents[1]/'next'
local=base/'tools/lean-4.36.0-windows/bin/lean.exe'
lean=sys.argv[1] if len(sys.argv)>1 else str(local) if local.is_file() else 'lean'

def run(folder,*args):
    result=subprocess.run([lean,*args],cwd=folder,env=dict(os.environ,LEAN_PATH=str(folder)),
                          encoding='utf8',stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
    print(result.stdout,end='')
    if result.returncode or any(s in result.stdout for s in ('warning:', 'sorryAx', 'error:')):
        raise RuntimeError('Lean did not pass')
    return result.stdout

with TemporaryDirectory() as directory:
    work=Path(directory)
    shutil.copy(base/'lean/lean-toolchain',work)
    if '4.36.0' not in run(work,'--version'):
        raise RuntimeError('Expected Lean 4.36.0')
    for src in [base/'lean/BH.lean',here/'Replicate.lean']:
        shutil.copy(src,work)
        output=run(work,'-o',src.stem+'.olean',src.name)
    required={'length_replica','all_null','quota','all_three','pointwise',
              'averaged','global_bound','finite_bound'}
    standard={'propext','Classical.choice','Quot.sound'}
    for line in output.splitlines():
        if not line.startswith("'BH.Replicate."):
            continue
        name=line.split("'")[1].split('.')[-1]
        if name not in required:
            raise RuntimeError('Unexpected or duplicate declaration')
        required.remove(name)
        if line.endswith('does not depend on any axioms'):
            continue
        if 'depends on axioms: [' not in line or not line.endswith(']'):
            raise RuntimeError('Missing axiom report')
        used=set(line.split('[')[1][:-1].split(', '))
        if not used<=standard:
            raise RuntimeError('Extra axioms detected')
    if required:
        raise RuntimeError(f'Missing declarations {required}')
    print('PASS eight Lean declarations, standard axioms only')
