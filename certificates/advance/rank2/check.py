"""Compile the two sources in isolation with Lean 4.36.0."""
import os,shutil,subprocess,sys
from pathlib import Path
from tempfile import TemporaryDirectory

here=Path(__file__).resolve().parent
base=here.parents[1]/'next'
local=base/'tools/lean-4.36.0-windows/bin/lean.exe'
lean=sys.argv[1] if len(sys.argv)>1 else str(local) if local.exists() else 'lean'

with TemporaryDirectory() as folder:
    work=Path(folder)
    shutil.copy(base/'lean/lean-toolchain',work)
    def run(*args):
        output=subprocess.check_output([lean,*args],cwd=work,env=dict(os.environ,LEAN_PATH=folder),encoding='utf8')
        print(output,end='')
        if any(s in output for s in ('warning:','sorryAx','error:')):
            raise RuntimeError(output)
        return output
    if '4.36.0' not in run('--version'):raise RuntimeError('Lean version')
    for src in [base/'lean/BH.lean',here/'Seven.lean']:
        shutil.copy(src,work)
        result=run('-o',src.stem+'.olean',src.name)
    if "'BH.Seven.expansion' does not depend on any axioms" not in result:
        raise RuntimeError(result)
