"""Arb checks for the finite examples and asymptotic constants in phase.md."""
from flint import arb, ctx

assert __debug__
ctx.prec = 128
rt = arb(2).sqrt()
norm = 1/(2*arb.pi()).sqrt()


def z(p):
    return rt*(2*p).erfcinv()


def phi(x):
    return norm*(-x*x/2).exp()


def gap(h):
    return (phi(z(h))-phi(z(2*h))/2)/h


def examples():
    n = 1024
    q = arb(1)/10**7
    h = q/(n+1)
    y = arb(646)/100-z(2*h)
    assert q<arb(1)/50
    for e in (arb(0),arb(1)/10**8):
        p = 1-(n-1)*e
        assert p>0 and 1-n*p/(n+1)>0
        r = p/arb(n+1).sqrt()
        sigma = (1-r*r).sqrt()
        assert 32*abs(y-r*z(h/100))<sigma
        assert 32*abs(y-r*z(2*h))<sigma
        gain = n*r/sigma*phi(arb(1)/32)*(gap(h)-gap(h/100)/100)
        mixed = (n+gain-100*(n+1)*q)/(n+1)
        null = 1+n*q
        assert mixed>arb('1.0003')>arb('1.00011')>null
        print('epsilon',e.str(6),'gain',gain.str(14),'mixed lower',mixed.str(14))
    print('null upper',null.str(14))


def constants():
    L = arb(2).log()
    A = (L*norm)**2
    B = A+L-4
    V = 1+L*L/12
    C = A+(8-L+L*L/4)/A-V
    c = (-B/2).exp()/L
    t = 1-(B+2)/(2*A)-C/2
    assert L/(14*arb.pi()).sqrt()>arb('0.1')
    assert t<0
    for label,v in [('gamma',A/2),('c',c),('tau',t)]:
        print(label,v.str(18))


if __name__=='__main__':
    examples()
    constants()
