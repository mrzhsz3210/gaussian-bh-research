"""Angular kernel in the same format as night/low, for h=q/4."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'night/low'))
import kernel
from flint import arb

levels = ['0','1e-6','0.001','0.02','0.05','0.1']
def build(n,f,path):
    kernel.qs=[arb(t)*5/4 for t in levels]
    original=kernel.knots
    kernel.knots=lambda d:[x for x in original(d) if x<=2000*d]
    kernel.build(n,f,path)
if __name__=='__main__':
    build(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3])
