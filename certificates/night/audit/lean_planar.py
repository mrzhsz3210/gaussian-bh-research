"""Emit the finite angular partition for Lean. No numerical trigonometry is used."""
from planar import branch,dist
from pathlib import Path
import subprocess,sys,re
here=Path(__file__).resolve().parent
def emit(tree,l,h):
    if type(tree) is int:
        k=tree
        r=min([k,24-k]+[dist(k,i,j)for i,j in zip(l,h)])
        return f'(.leaf {k} {r})'
    j,m,a,b=tree
    left=emit(a,l,[min(x,m) if i<=j else x for i,x in enumerate(h)])
    right=emit(b,[max(x,m+1) if i>=j else x for i,x in enumerate(l)],h)
    return f'(.fork .{"abcdef"[j]} {m}\n{left}\n{right})'
def source():
    bound=emit(branch([0]*6,[23]*6),[0]*6,[23]*6)
    return (here/'planar_base.txt').read_text(encoding='utf-8-sig').replace('WITNESS_TREE',bound)
if __name__=='__main__':
    assert __debug__
    path=here/'Circle.lean'
    text=source()
    if path.exists():assert path.read_text(encoding='utf-8-sig')==text
    else:path.write_text(text,encoding='utf-8')
    lean=Path(sys.argv[1]).resolve()if len(sys.argv)==2 else 'lean'
    proc=subprocess.run([lean,'-j1',path.name],cwd=here,encoding='utf8',stdout=-1,stderr=-2)
    print(proc.stdout,end='')
    proc.check_returncode()
    assert not re.search(r'error:|warning:|sorryAx|Lean\.ofReduceBool|native_decide',proc.stdout)
    assert proc.stdout.count("'BH.Circle.")==3
