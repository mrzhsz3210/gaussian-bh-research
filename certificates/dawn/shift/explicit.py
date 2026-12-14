"""Explicit centered witnesses. No maximization over the signal intercept."""
from math import comb
from flint import arb,ctx
from audit import conditional,panel
assert __debug__
ctx.prec=160
rt=arb(2).sqrt()
def tail(x):
    return (x/rt).erfc()/2

def fixed(n,D,gate):
    logs=[None]+[arb(k).log() for k in range(1,n+2)]
    def score(t):
        p=[None]+[tail((t+D*D/2-l)/D) for l in logs[1:]]
        return t.exp()*conditional(p,gate)
    # Both tails are discarded for lower bounds.
    value=panel(score,arb(-20),arb(72),30,4,(76+8*n/(D*D)).exp(),1)
    assert value.rad()<arb('1e-7')
    return value

def check(n,D,c,s):
    K=n+1
    v=D*D*(n-1)/n
    x=D*D/2+c+arb(2).log()
    assert 0<x<16 and 0<v<30 and K<=43
    u=x-arb(2).log()
    def single(k):
        y=u-arb(k).log()
        return k*tail((y-v/2)/v.sqrt())-u.exp()*tail((y+v/2)/v.sqrt())
    def bound(k,r,a):
        w=(a-arb(k).log()+v/2)/v.sqrt()
        p=tail(w)
        slope=r*(-w*w/2).exp()/((2*arb.pi()*v).sqrt()*p)
        assert slope>1
        return comb(n,r)*a.exp()*p**r/(slope-1)
    basic=fixed(n,D,K+1)
    opp=fixed(n,D,2) if s==2 else arb(0)
    gain=n*(single(2)/2-single(1))
    late=bound(2,2,u)/2+sum(bound(k,k,u) for k in range(2,n+1))
    early=sum(bound(k,k-1,x-arb(k).log())/k for k in range(3,K+1))
    total=basic+opp+gain-late-early
    print('K',K,'x',x.str(15),'pure',basic.str(14),'opposite',opp.str(14))
    print('gain',gain.str(14),'late',late.str(10),'early',early.str(10))
    print('limit lower estimate',total.str(15),'ratio',(total/(s*K)).str(15))
    assert total>s*K+arb('0.022')
    # Errors for z >= 10^6 in units of h per tail.
    delta=arb('2e-8')
    assert (-arb(80)).exp()+n*K*tail((arb(80)-arb(K).log()-v/2)/v.sqrt())<arb('1e-10')
    assert (delta.exp()-(-delta).exp())*(n*K*(K+1)/2+n*K*(K-1))<arb('0.0047')
    assert total-s*arb('0.0048')>s*K*(1+(arb('0.0008') if s==1 else arb('0.00013')))
    print('PASS finite',K)

if __name__=='__main__':
    check(19,arb(47)/10,-arb(118)/100,1)
    check(42,arb(532)/100,-arb(96)/100,2)
