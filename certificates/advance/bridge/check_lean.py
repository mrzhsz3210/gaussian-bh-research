"""Compile the angular partition, the rank comparison and the all-null lower bound."""
from pathlib import Path
import os,sys,shutil,subprocess,tempfile
here=Path(__file__).resolve().parent
base=here.parents[1]/'next'
local=base/'tools/lean-4.36.0-windows/bin/lean.exe'
lean=sys.argv[1] if len(sys.argv)>1 else str(local) if local.is_file() else 'lean'
with tempfile.TemporaryDirectory() as folder:
    shutil.copy(base/'lean/lean-toolchain',folder)
    def run(*args):
        s=subprocess.check_output([lean,*args],cwd=folder,env=dict(os.environ,LEAN_PATH=folder),encoding='utf8')
        print(s,end='',flush=True)
        return s
    if '4.36.0' not in run('--version'):raise RuntimeError('Lean version')
    for f,names in [(base/'lean/BH.lean','rank_equal_count restore leave_one_out'),
                    (here/'Cover.lean','small_cover large_cover cover'),
                    (here/'Variation.lean','enter order slots chord'),
                    (here.parent/'strong/Strong.lean','pointwise')]:
        shutil.copy(f,folder)
        lines=run('-o',f.stem+'.olean',f.name).splitlines()
        prefix='BH.' if f.stem=='BH' else 'BH.'+f.stem+'.'
        if len(lines)!=len(names.split()):raise RuntimeError(f.name)
        for line,name in zip(lines,names.split()):
            header="'"+prefix+name+"' "
            if not line.startswith(header) or line[len(header):] not in (
                'does not depend on any axioms',
                'depends on axioms: [propext, Quot.sound]',
                'depends on axioms: [propext, Classical.choice, Quot.sound]'):
                raise RuntimeError(line)
