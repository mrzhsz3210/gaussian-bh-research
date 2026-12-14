"""Exact assembly for the old and new four-null bounds and nearby levels."""
from fractions import Fraction as F
from math import comb
from flint import arb,ctx

assert __debug__
q=F(1,20)
lo,hi=F('0.0499988'),F('0.05000054')
bound=F(180509,3600000)
null=F('0.05014534687120033159')
old={'duoplus':F(1512664784295149,30198988800000000),
     'trio':F(377684062848017,7549747200000000),
     'regular':F(589889597509,11796480000000)}
assert max(old.values())<bound

def check():
    from reproduce import read
    wide=read('wide')
    paired=read('paired')
    v=[p['max']+sum(r['max']for r in p['gates']) for p in wide]
    w=[sum(f['max']for f in p['truth'])+sum(r['max'][0]+r['max'][1]+4*r['max'][2]for r in p['gates'])for p in paired]
    assert all(p['scale']==60000 for p in wide) and all(p['scale']==36000 for p in paired)
    assert v==[360961,361018,360984,361012,361015,360994]
    assert w==[216483,216512,216510,216503,216513,216516]
    assert max(F(max(v),7200000),F(max(w),4320000),*old.values())==bound
    ctx.prec=128
    r=arb(68207)/500000
    def tail(x):return (x/arb(2).sqrt()).erfc()/2
    assert tail(2)>arb(1)/60 and tail(arb(3)/2)>arb(1)/20
    assert (-4*r/(1-r)).exp()/(1-r*r).sqrt()<arb(11)/20
    assert (-9*r/4).exp()<arb(3)/4
    density=[None,F(1),F(11,20),*[F(3,4)**comb(k,2)for k in range(3,7)]]
    loss=sum(k*comb(5,k-1)*density[k]*((k*q-lo)/6)**(k-1) for k in range(1,7))
    assert loss<F(21,20)
    n,m=4,2
    down=F(n,6)*(F(m*(m+1),2)+m*(n-1)*q)
    up=F(n,6)*(n*(m+1)+(n-1)*max(0,7*hi-m-1))
    assert down==F(11,5) and up==8 and 1-5*q==F(3,4)
    left=null-bound-(down+F(21,20))*(q-lo)
    right=null-bound-(up-F(3,4))*(hi-q)
    assert min(left,right)>F(4,10**8)
    print('PASS bounds',bound,'loss',loss,'interval',lo,hi,'margins',left,right)

if __name__=='__main__':check()
