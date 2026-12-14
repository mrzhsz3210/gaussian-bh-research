"""Tighten the conditional derivatives and double the trivariate angular grid."""
from pathlib import Path
from build import flags,run
from array import array
from hashlib import sha256
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import tables

base=Path(__file__).resolve().parent
def source():
    src=base.parent.joinpath('triple.cpp').read_text(encoding='utf-8-sig')
    extra=base.joinpath('tight.hpp').read_text(encoding='utf-8-sig')
    extra=extra.replace('auto m=pos(one-sq(x));','''I first=x.lo*x.lo,second=x.hi*x.hi;
        Interval m{max(I(0),Q-max(first,second)/Q-1),
            x.lo<=0&&x.hi>=0?Q+1:Q-min(first,second)/Q+1};''')
    src=src.replace('A=16384','A=32768').replace('n<=4096','n<=8192')
    src=src.replace('toll[F],lo,hi','toll[F],offset[F],slope[F],lo,hi')
    src=src.replace('toll[f]=min(tick(start),tick(end));','''toll[f]=min(tick(start),tick(end));
            offset[f]=toll[f]-tick(mid);
            slope[f]=32*P*(transfer[f][i+1]-transfer[f][i]);''')
    src=src.replace('struct Tight {',extra+'\nstruct Tight {')
    src=src[:src.index('        auto mul=[]')]+'''        Conditional bound({a.lo,a.hi},{b.lo,b.hi},{c.lo,c.hi});
'''+src[src.index('        constexpr I S=P/65536;'):]
    src=src[:src.index('            I l=zi[p/6]')]+'''            I lo[6],hi[6];
            for(int k=0;k<6;k++){
                auto v=bound.range(d.z[p/6],d.z[p%6],d.z[k]);
                lo[k]=bound.norm.lower(v.lo)/(P/S);
                hi[k]=S-bound.norm.lower(-v.hi)/(P/S);
            }
'''+src[src.index('            for(int f=0;f<nrows;++f){\n                auto t=split'):]
    src=src.replace('I r=side[f][j],den=', 'I r=3*side[f][j]+(j?-a.slope[f]:a.slope[f]),den=')
    src=src.replace('min(adjust[f],a.side[x][f]);','min(adjust[f]+a.offset[f],3*a.side[x][f]);')
    src=src.replace('upper[f]+=3*t.adjust[f];','upper[f]+=t.adjust[f];')
    return src

def prepare(path):
    run(flags+['-x','c++','-','-o',str(path/'triple.exe')],input=source().encode(),check=True)
    old=tables.A
    tables.A=32768
    tables.init()
    dest=path/'inputs.bin'
    with dest.open('wb') as f:
        array('q',tables.common()).tofile(f)
        tables.level().tofile(f)
    tables.A=old
    print('input',sha256(dest.read_bytes()).hexdigest(),flush=True)
