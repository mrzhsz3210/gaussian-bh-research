"""Recompute the three four-null subcases and their gate tables in isolation."""
from pathlib import Path
from shutil import copyfile
from tempfile import TemporaryDirectory
from subprocess import run
from fractions import Fraction as F
from levels import old
import os,sys

assert __debug__
base=Path(__file__).resolve().parent
source=base.parents[1]/'night'/'finite6'
files=['join.py','wide/check.py','duo/gates.py','duo/verify.py','duoplus/check.py',
       'duoplus/lower.py','trio/costs.py','trio/verify_trio.py','regular/audit.py',
       *[f'{d}/prices.txt'for d in old]]

def replay(tmp):
    for f in files:
        (tmp/f).parent.mkdir(parents=True,exist_ok=True)
        copyfile(source/f,tmp/f)
    def call(folder,script):
        print('replay',folder,script,flush=True)
        return run([sys.executable,'-B','-u',script],cwd=tmp/folder,check=True,
                   capture_output=True,text=True).stdout
    for folder,name in [('duo','gates'),('trio','costs')]:
        text=call(folder,name+'.py')
        path=Path(folder)/(name+'.txt')
        assert text.splitlines()==(source/path).read_text(encoding='utf-8-sig').splitlines()
        (tmp/path).write_text(text,encoding='utf-8')
        print('PASS regenerated',path,len(text.splitlines()),'lines',flush=True)
    for folder,script in [('duoplus','check.py'),('trio','verify_trio.py'),('regular','audit.py')]:
        text=call(folder,script).splitlines()
        rows=[line.split() for line in text if 'center ' in line]
        assert text[-1]=='PASS' and len(rows)==1
        row=rows[0]
        assert F(row[row.index('center')+1])==old[folder]
        print('PASS',folder,'center',old[folder],flush=True)

if __name__=='__main__':
    os.environ['PYTHONPATH']=os.pathsep.join(filter(None, (str(base.parents[1]/'.deps'),
                                                           os.environ.get('PYTHONPATH'))))
    for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[name]='1'
    (base/'work').mkdir(exist_ok=True)
    with TemporaryDirectory(dir=base/'work')as fn:replay(Path(fn))
