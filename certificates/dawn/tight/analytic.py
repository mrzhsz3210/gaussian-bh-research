"""Exact polynomial, finite cases, and Arb bounds for the analytic steps."""
from itertools import product
from fractions import Fraction as F
from flint import arb,ctx,fmpz_poly
from rules import domains
ctx.prec=128
pi=arb.pi()
phi0=1/(2*pi).sqrt()
def sf(x):
    return (x/arb(2).sqrt()).erfc()/2

def mills():
    # z=(x+19)/10, lower continued fraction A/B at depth 10.
    # Recursion m_k=(z+(k+1)*m_{k+1})^{-1}.
    x=fmpz_poly([19,1])
    a,b=fmpz_poly([0]),fmpz_poly([1])
    for k in range(10,0,-1):
        a,b=10*b,x*b+10*k*a
    p=100*b*a*a-(10*b-x*a)*(10*b*b+7*a*a)
    assert p.degree()==26 and all(t>0 for t in p.coeffs())
    assert sf(arb(19)/10)>arb(1)/40
    assert arb(2).log()<arb(7)/10 and phi0*arb(2).log()<arb(277)/1000
    print('PASS Mills polynomial',p.degree(),min(p.coeffs()))

def close():
    for t in product(range(5),repeat=3):
        near=sum(1 for a,b in product(t,repeat=2) if a==3 and b==4)
        far=sum(1 for a,b in product(t,repeat=2) if b>=a+2)
        price=sum([8,8,8,6,0][a] for a in t)-3*near+24*far
        for x in range(5):
            b=t+(x,)
            r=max(j for j in range(5) if sum(y<j for y in b)>=j)
            assert price*max(1,r)>=24*sum(y<r for y in t)
    # For any straddling gap at levels i,i+1, i<=3.
    assert arb(4)/3> (arb(28)/100*200/199).exp()
    assert (arb(1)/16)*phi0 *(-arb(1)/512).exp() > arb(1)/50
    assert 12*(arb(1)/512-((arb(28)/100)*16)**2/2).exp() < arb(1)/10
    print('PASS close cells',5**4)

def C(x,t,w):
    p=(arb(t)/x).log()/w
    return x*sf(w/2-p)+t*sf(w/2+p)
def switch():
    w0=(arb('4.5').log()).sqrt()
    m=C(1,3,w0)-C(2,3,w0)/2
    assert arb('0.16051079843715')<m<arb('0.16051079843716')<arb(161)/1000
    print('PASS maximum of first difference',m)
    for g,a,b,pay in domains('F'):
        if g>0:continue
        if g==0:
            assert pay>=161
            continue
        t=arb(a)/10
        assert t>=1 and pay>=50
        # Range 0..6, then 277/6 < 50.
        top=arb(0)
        for i in range(6000):
            v=min(F(161),F(277000,max(1,i)))
            bound=arb(v.numerator)/v.denominator+g*C(1,t,arb(i+1)/1000)
            top=top.max(bound)
        assert top<pay
        print('PASS correction',g,a,b,top,'<',pay)

if __name__=='__main__':
    assert __debug__
    mills()
    close()
    switch()
