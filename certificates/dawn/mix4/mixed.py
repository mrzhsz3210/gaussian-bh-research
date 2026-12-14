"""Uniform two-sided mixed bound for all 0<q<=1/20."""
from flint import arb,ctx

assert __debug__
ctx.prec = 96
root = arb(2).sqrt()
norm = 1/(2*arb.pi()).sqrt()


def tail(x):
    return (x/root).erfc()/2


def ratio(r):
    return ((1-r)/(1+r)).sqrt()


y,v = [(1-arb(k)/80).erfinv()*root for k in (4,2)]
d = v-y


def moderate(n):
    peak = arb(0)
    assert n%5==0
    for j in range(3*n//5):
        a,b = arb(j)/n,arb(j+1)/n
        top = ratio(b)*v
        width = d/(1-b*b).sqrt()
        assert top>width
        shell = tail(top-width)-tail(top)
        peak = peak.max(arb(13)/12*tail(y/ratio(a))+shell/4)
    return peak


def large():
    t = ratio(arb(3)/5)
    shell = norm*(t*d+d/y*root*(-arb(1)/2).exp())
    return arb(13)/12*tail(y/t)+shell/4


if __name__=='__main__':
    lo,hi = moderate(100),large()
    print('maximum charges: moderate',lo.str(10),'large',hi.str(10))
    assert lo<arb(31)/1000 and hi<arb(31)/1000
    print('PASS 0<q<=0.05 mixed, n=3, FDR/q < 0.984')
