"""Join audited component bounds and the three level intervals, using rationals only."""
from fractions import Fraction as Q
from pathlib import Path
import re

assert __debug__
here=Path(__file__).resolve().parent
def read(file):
    return (here/file).read_text(encoding='utf-8-sig').splitlines()

assert read('all.txt')==read('trap.txt')
scores={line.split()[1]:Q(line.split()[-1]) for line in read('audit.txt') if line.startswith('ordered ')}
for name,log in [('close','../close/log'),('mixed','../close/mixed/log'),
                 ('dual','../close/dual/log'),('thin','../thin/check'),
                 ('star2','../star/log2'),('seven32','../seven32/join')]:
    lines=read(log+'.txt')
    bounds=[Q(s.split()[-1]) for s in lines if s.startswith(('upper ','FDR upper ')) or
            (name=='seven32' and not s.startswith('PASS'))]
    assert max(bounds)==scores[name]
for k in 'ABCD':
    v=[Q(s.split()[-1]) for s in read('all.txt') if s.startswith('FDR upper '+k)]
    assert len(v)==8 and max(v)==scores['bridge'+k]
scores.pop('star1')
assert len(scores)==10
ceiling=max(scores.values())
assert ceiling==scores['thin']==Q(20039,400000)
print('Main maximum',ceiling)
def lower_bounds():
    for line in read('../strong/verify.txt'):
        if not line.startswith('PASS s_5'):continue
        q,mid,radius,limit=re.fullmatch(r'PASS s_5\(([\d.]+)\) >= \[([\d.]+) \+/- ([\de.-]+)\] > ([\d.]+)',line).groups()
        assert Q(mid)-Q(radius)>Q(limit)
        yield Q(q),Q(limit)
lower=dict(lower_bounds())
l,c,d,u=map(Q,['0.049975','0.05','0.050007','0.050008'])
assert l<c<d<u<Q(1,3) and set(lower)=={l,c,d}
for a,b in [(l,c),(c,d),(d,u)]:
    cost=Q(4,5)*(1+3*c)*(c-a) if b<=c else Q(32,5)*(b-c)
    gap=lower[a]-ceiling-cost
    assert gap>0
    print('q',a,b,'mixed <=',ceiling+cost,'all null >',lower[a],'gap >',gap)
print('PASS')
