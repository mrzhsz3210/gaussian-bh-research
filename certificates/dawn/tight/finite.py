"""Tighter correction on two closed level intervals, by right sums."""
from flint import arb,ctx
from rules import domains,extra
ctx.prec=96
two=arb(2).sqrt()
phi0=1/(2*arb.pi()).sqrt()
def z(p):
    return two*(2*p).erfcinv()
def M(p):
    return phi0*(-z(p)**2/2).exp()/p
def run(a,b,row):
    lo,hi=arb(a)/400,arb(b)/400
    n,m=384,256
    x=[z(lo*i/m) for i in range(1,m+1)]
    factor=1000*phi0*(M(hi)-M(2*hi))
    for d in domains('F'):
        g,t,_,_=d
        if g>=0:continue
        y=z(lo*t/10)
        top=arb(0)
        for i in range(n):
            l,r=arb(i)/n,arb(i+1)/n
            bound=arb(161)
            if i+1<n:
                bound=bound.min(factor*r/(1-r*r).sqrt())
            if bound<top:continue
            s=two*(1-l*l).sqrt()
            mass=sum(((y-l*w)/s).erfc() for w in x)/(2*m)
            top=top.max(bound+g*mass)
        assert top<extra(d,row),(a,b,t,top)
        print('PASS',a,b,g,t,top,'<',extra(d,row),flush=True)

if __name__=='__main__':
    assert __debug__
    run(2,5,30000)
    run(5,'7.5',40000)
    run('7.5',10,40000)
