"""Re-run all new numerical certificates in a clean temporary directory."""
from pathlib import Path
import os, shutil, subprocess, sys, tempfile

root=Path(__file__).resolve().parent
if not __debug__ or os.environ.get('PYTHONOPTIMIZE'):
    raise RuntimeError('Enable Python assertions')
env=dict(os.environ, OMP_NUM_THREADS='3', PYTHONUTF8='1')
deps=root.parent/'.deps'
if deps.exists():
    env['PYTHONPATH']=str(deps)
steps={'audit':'partitions superposition obstruction','general':'highdim one5',
       'seven':'one two same equal three unrestricted3','five':'general k5 four tail finite',
       'large':'verify'}

def run(cwd,*cmd):
    return subprocess.run(cmd,cwd=cwd,env=env,check=True,stdout=subprocess.PIPE,
                          encoding='utf-8').stdout

def match(folder,name,data):
    expected=(root/folder/name).read_text(encoding='utf-8-sig')
    if sorted(data.splitlines())!=sorted(expected.splitlines()):
        raise ValueError('log mismatch: '+folder+'/'+name)
    print('PASS',folder+'/'+name,len(data.splitlines()),'lines',flush=True)

with tempfile.TemporaryDirectory() as tmp:
    for folder in steps:
        dst=Path(tmp)/folder
        dst.mkdir()
        for f in (root/folder).iterdir():
            if f.suffix in ('.py','.cpp','.hpp','.json') or f.name=='weights.txt':
                shutil.copyfile(f,dst/f.name)
    def py(folder,script):
        return run(Path(tmp)/folder,sys.executable,'-B',script+'.py')
    print(py('general','partition_check').strip(),flush=True)
    for folder,scripts in steps.items():
        for script in scripts.split():
            log='certificate.txt' if script=='verify' else script+'.txt'
            match(folder,log,py(folder,script))
    audit=Path(tmp)/'audit'
    match('audit','arb_records.txt',py('audit','make_arb'))
    run(audit,'g++','-O3','-Wall','-Wextra','-std=c++17','-fopenmp','-ftrapv','strict.cpp','-o','strict.exe')
    result=run(audit,str(audit/'strict.exe'))
    match('audit','certificate.txt',result)
    (audit/'certificate.txt').write_text(result,encoding='utf-8')
    match('audit','check.txt',py('audit','check'))
print('PASS all numerical certificates')
