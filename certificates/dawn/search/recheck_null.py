"""Check fixed rational benchmarks without running the floating-point search."""
from fractions import Fraction as Q
from null_arb import certified,arb
from pathlib import Path
import json
rows=json.loads(Path('benchmarks.json').read_text(encoding='utf-8'))
assert len({x['q'] for x in rows})==len(rows)==46
for x in rows:
    d=x['d']
    assert d in [2,3,6]
    q,r=Q(x['q']),Q(x['r'])
    assert 0<q<1
    v=x['floor14']
    assert isinstance(v,int)
    if r==-1:
        assert d==2 and Q(1,2)<=q<=Q(2,3) and 3*q-1>=Q(v,10**14)
    elif r==0:
        assert q>=Q(v,10**14)
    else:
        ball=certified(q,r,d)
        assert ball>arb(v)/10**14
        if q==Q(1,20):
            assert d==6 and r==Q(-68207,500000)
            assert arb('.05014534687119')<ball<arb('.05014534687121')
            print('q=1/20, r=-68207/500000',ball)
assert any(Q(x['q'])==Q(1,20) for x in rows)
print('PASS 46 pointwise lower bounds')

