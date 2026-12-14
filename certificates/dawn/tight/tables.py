"""Regenerate and kernel-check one Lean theorem per integer price row."""
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

from cells import system
from review import integer_data

here = Path(__file__).resolve().parent
header = """import Prices
open BH.Price
set_option maxHeartbeats 20000000
set_option maxRecDepth 16384
"""

def literal(key, proof):
    w, u, nu = proof
    split = key[0] != 'B'
    sizes = (2,1) if split else (3,)
    assert len(nu) == len(sizes)
    gate = 1
    if key[0] == 'F':
        gate = [1,1,1,0,-230,-230,-230,-210,-200,-170,0,0,0][int(key[1:3])]
    def table(i):
        _, _, keys, edges = system(sizes, i)
        limits = [[max(v[a]-v[b] for a,b,j in edges if j==k)
                   for k in range(len(keys))] for v in u[i]]
        return f'⟨{w[i]}, {u[i]}, {limits}⟩'
    right = table(int(split))
    other = nu[1] if split else 0
    return (f'def R{key} : Row := ⟨{table(0)}, {right}, {str(split).lower()}, '
            f'{gate}, {nu[0]}, {other}⟩\n'
            f'theorem S{key} : certified R{key} := by decide +kernel\n'
            f'#print axioms S{key}\n')

def run(exe, dest):
    os.environ['LEAN_PATH'] = str(dest)
    for source in [here.parents[1]/'next/lean/BH.lean', here/'Prices.lean']:
        subprocess.run([exe, '-j1', '-o', str(dest/source.with_suffix('.olean').name),
                        source.name], cwd=source.parent, check=True)
    data = json.loads((here/'prices.json').read_text(encoding='utf8'))
    rows = sorted(integer_data())
    assert len(rows) == 664
    fingerprint = hashlib.sha256()
    for start in range(0,len(rows),16):
        keys = rows[start:start+16]
        code = (header+''.join(literal(k,data[k]) for k in keys)).encode()
        fingerprint.update(code)
        (dest/'Batch.lean').write_bytes(code)
        proc = subprocess.run([exe, '-j2', 'Batch.lean'], cwd=dest,
                              stdout=-1, stderr=-2, encoding='utf8')
        expected = [f"'S{k}' depends on axioms: [propext]" for k in keys]
        if proc.returncode or proc.stdout.strip().splitlines() != expected:
            raise RuntimeError(proc.stdout)
        print('PASS kernel rows',start+1,start+len(keys),keys[0],keys[-1],flush=True)
    print('SHA256 concatenated Lean sources',fingerprint.hexdigest())
    print('PASS 664 Lean certificates, 415000 labelled states plus potential edges, propext only')

if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    os.chdir(here)
    exe = shutil.which(sys.argv[1] if len(sys.argv)>1 else 'lean')
    if exe is None: raise FileNotFoundError('Lean 4.36.0')
    with tempfile.TemporaryDirectory() as tmp:
        run(str(Path(exe).resolve()), Path(tmp))
