"""Specialize and run the four existing certificate checks in this directory."""
from pathlib import Path
import sys

assert __debug__
jobs={
    'triple':('../price/verify.cpp', [('../one/prices.txt','prices.txt'), ('for(int a=8;a<32;', 'for(int a=7;a<32;')]),
    'gate':('../gate/verify.py', [("Path(__file__).resolve().parents[1].joinpath('one/gates.txt')","Path('gates.txt')"),
            ('i*(T//8),(i+1)*(T//8),R if i==0 else 0) for i in range(8)',
             'i*(T//64),(i+1)*(T//64),R if i<7 else 0) for i in range(64)')]),
    'join':('../one/join.py',[('val<Q(1,20)','val<Q(501,10000)')]),
    'audit':('../price/audit.py',[('../one/prices.txt','prices.txt'), ('range(8,32)','range(7,32)')])
}
name=sys.argv[1]
src,changes=jobs[name]
s=Path(src).read_text(encoding='utf-8-sig')
for old,new in changes:
    assert old in s
    s=s.replace(old,new)
if name=='triple':
    Path('verify.cpp').write_text(s,encoding='utf-8')
else:
    exec(compile(s,src,'exec'))
