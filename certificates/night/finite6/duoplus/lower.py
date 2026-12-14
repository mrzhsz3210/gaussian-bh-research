"""Six all-null values in three identical pairs. Pair inclusion with a triple correction."""
from flint import arb,acb,ctx
from fractions import Fraction as Q
assert __debug__

def comparison(q):
    ctx.prec=112
    a=arb(q.numerator)/q.denominator/3
    rho=-arb(9)/50
    x,y=[(2*j*a-1).erfinv()*arb(2).sqrt() for j in (1,2)]
    def joint(i,z):
        def f(t,analytic):
            d=1-t*t
            return (-(z*z+y*y-2*t*z*y)/(2*d)).exp()/d.sqrt(analytic=analytic)
        return 2*i*a*a+acb.integral(f,0,rho).real/(2*arb.pi())
    c12=joint(1,x)
    c22=joint(2,y)
    arg=y*(1-2*rho/(1+rho))/(1-2*rho*rho/(1+rho)).sqrt()
    conditional=(1+(arg/arb(2).sqrt()).erf())/2
    return 3*a+3*(c22-2*c12)-2*c22*conditional

def compare(n,upper):
    assert n in (4,5)
    u=Q(1,20)
    lower,g,h=(Q(49986,10**6),Q(11,5),Q(8)) if n==4 else (Q(49980,10**6),Q(1),Q(25,3))
    for l,r,k in [(lower,u,g),(u,Q(50005,10**6),h)]:
        value=comparison(l)
        bound=upper+k*(r-l)
        print(n,'truths',l,r,'mixed upper',bound,'null lower',value.str(20))
        assert arb(bound.numerator)/bound.denominator<value

if __name__=='__main__':
    compare(5,Q(28853,576000))

