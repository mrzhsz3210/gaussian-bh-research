"""Generate explicit Lean source from the integer price tables and replay in the kernel."""
from pathlib import Path
import json,re,sys,subprocess
here=Path(__file__).resolve().parent
low=here.parent/'low'
def source():
    coeff=json.loads((low/'weights.json').read_text(encoding='ascii'))
    rec={}
    for line in (low/'caps.txt').read_text(encoding='ascii').splitlines():
        key,*rest,_,_=line.split()
        assert key not in rec
        rec[key]=[int(r.split('@')[0])for r in rest]
    sizes={'T':(3,1),'F':(4,),'A':(2,2),'B':(2,2),'C':(2,2),'D':(2,2),'E':(2,2),'G':(2,2)}
    blocks=[]
    def num(x):return f'({x})'if x<0 else str(x)
    for sl in range(5):
        for sub in range(4):
            lines=[]
            for branch,sz in sizes.items():
                count={'A':6,'B':9}.get(branch,8)
                for gate in range(count):
                    code=f'{sl}{branch}{gate}'
                    W=coeff[code][0]
                    c=sum(n*sum(a[0]for a in b) for n,b in zip(sz,W,strict=True))
                    key=code+str(sub)
                    vals=rec.pop(key)
                    assert len(vals)=={'T':4,'F':2}.get(branch,5)
                    lines.append('  line '+' '.join(map(num,[c]+vals+[0]*(5-len(vals))))+' /- '+key+' -/')
            assert len(lines)==63
            blocks.append('def panel%d : List Row := [\n'%len(blocks)+',\n'.join(lines)+']\n')
    assert not rec and len(coeff)==315
    header="""import Init
/- 1260 price sums. The inputs are the bounds exported by the analytic program.
   Numerical integration and the pointwise Gaussian inequalities are external. -/
namespace BH5.Caps
structure Row where
  make ::
  k : Int
  a : Int
  b : Int
  c : Int
  d : Int
  e : Int
def line := Row.make
def cost (x : Row) : Int := 10000000*x.k+x.a+x.b+x.c+x.d+x.e
def valid (q : List Row) : Bool :=
  q.length == 63 && q.all (fun r => decide (cost r ≤ 29990667044214))
set_option maxHeartbeats 4000000
"""
    footer="""
theorem all_panels : panels.length = 20 ∧ panels.all valid = true := by
  decide +kernel

theorem upper {p : List Row} (hp : p ∈ panels) (r : Row) (hr : r ∈ p) :
    cost r ≤ 29990667044214 := by
  have h : valid p = true := List.all_eq_true.mp all_panels.2 p hp
  unfold valid at h
  simp only [Bool.and_eq_true] at h
  have bound := List.all_eq_true.mp h.2 r hr
  exact of_decide_eq_true bound

theorem ratio {p : List Row} (hp : p ∈ panels) (r : Row) (hr : r ∈ p) :
    cost r * 1000000 < 999689 * (5 * 600000 * 10000000) := by
  have : cost r ≤ 29990667044214 := upper hp r hr
  omega

#print axioms all_panels
#print axioms upper
#print axioms ratio
end BH5.Caps
"""
    return header+''.join(blocks)+'def panels := ['+', '.join(f'panel{i}' for i in range(20))+']\n'+footer
if __name__=='__main__':
    assert __debug__
    path=here/'Caps.lean'
    text=source()
    if path.exists():assert text==path.read_text(encoding='utf-8')
    else:path.write_text(text,encoding='utf-8')
    lean=Path(sys.argv[1]).resolve() if len(sys.argv)==2 else 'lean'
    proc=subprocess.run([lean,'-j1',path.name],cwd=here,encoding='utf8',stdout=-1,stderr=-2)
    print(proc.stdout,end='')
    proc.check_returncode()
    assert not re.search(r'warning:|error:|sorryAx|Lean\.ofReduceBool|native_decide',proc.stdout)
    assert proc.stdout.count("'BH5.Caps.")==3

