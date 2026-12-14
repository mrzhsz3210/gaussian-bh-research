"""Optional cross-check with signed-overflow traps, on selected complete levels."""
import json, os, sys, tempfile
from pathlib import Path
import verify_sectors as v

def stable(path):
    return [s for s in path.read_text(encoding='ascii').splitlines()
            if not s.startswith('pending ')]

def compare(q):
    bundle=[]
    for p in v.CERT.glob('band*.json'):
        a,b=map(int,p.stem[4:].split('_'))
        if q in (a,b):bundle.append((json.loads(p.read_text()),int(b==q)))
    v.require(len(bundle)==(1 if q in (50000,614000) else 2),'missing level')
    cuts,tasks,_=v.jobs(q,bundle)
    old=v.EVIDENCE/f'{q}.log'
    new=Path(f'{q}.log')
    v.recompute(q,cuts,tasks,new)
    res=v.audit(q,cuts,tasks,new)
    v.require(res==v.audit(q,cuts,tasks,old),'totals')
    v.require(stable(old)==stable(new),'tree or bound changed')
    print('PASS signed-overflow trap build',q,'boxes',res[0],'slack',res[1],flush=True)

if __name__=='__main__':
    v.require(__debug__,'assertions required')
    build=sys.argv[1]
    if build not in ('checked','trap','clang_trap'):raise ValueError(build)
    v.BINARY=v.ROOT/(build+('.exe' if os.name=='nt' else ''))
    print('BINARY',build,v.digest(v.BINARY.read_bytes()),flush=True)
    with tempfile.TemporaryDirectory(dir=v.ROOT)as tmp:
        os.chdir(tmp)
        try:
            v.tables.common()
            qs=list(map(int,sys.argv[2:])) or sorted(int(p.stem) for p in v.EVIDENCE.glob('*.log'))
            v.require(bool(qs),'empty selection')
            for q in qs:compare(q)
        finally:os.chdir(v.ROOT)
