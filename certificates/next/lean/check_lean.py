"""Build into a fresh directory, with no dependency on previous .olean files."""
from pathlib import Path
from tempfile import TemporaryDirectory
import os, re, shutil, subprocess, sys

here = Path(__file__).resolve().parent
local = here.parent / 'tools' / 'lean-4.36.0-windows' / 'bin' / 'lean.exe'
lean = sys.argv[1] if len(sys.argv)>1 else str(local) if local.exists() else 'lean'
modules = ['BH', 'Four', 'High', 'Low', 'Layers', 'Partitions', 'Records', 'Copies']
allowed = {'propext', 'Quot.sound', 'Classical.choice'}

with TemporaryDirectory() as folder:
    dst = Path(folder)
    shutil.copyfile(here / 'lean-toolchain', dst / 'lean-toolchain')
    def run(*args):
        proc = subprocess.run([lean,*args],env=dict(os.environ, LEAN_PATH=str(dst)),
                              cwd=dst, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                              encoding='utf-8')
        print(proc.stdout,end='',flush=True)
        if proc.returncode or re.search(r'warning:|error:|sorryAx',proc.stdout):
            raise SystemExit('Lean failed')
        return proc.stdout
    if 'version 4.36.0' not in run('--version'):
        raise SystemExit('Expected Lean 4.36.0')
    total = 0
    for module in modules:
        file=module+'.lean'
        shutil.copyfile(here / file,dst / file)
        names = re.findall(r'^#print axioms (\S+)',(dst/file).read_text(encoding='utf-8-sig'),re.M)
        result=run('-o',module+'.olean',file)
        for name in names:
            line = next(x for x in result.splitlines() if x.startswith("'"+name+"' "))
            if 'does not depend on any axioms' not in line:
                used = re.fullmatch(r".*depends on axioms: \[(.*)\]",line)
                if not used or set(used[1].split(', '))-allowed:
                    raise SystemExit('Unexpected axiom list for '+name)
        total+=len(names)
    print('PASS',len(modules),'modules,',total,'axiom reports')


