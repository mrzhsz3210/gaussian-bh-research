"""Verified constants for the continuous three-angle check. Run before sweep.cpp."""
from flint import ctx,arb
from array import array
from fractions import Fraction as F

ctx.prec=100
N=2**18
A=2**16
L=4096
rt=arb(2).sqrt()
def num(x):
    return arb(x.numerator)/x.denominator

def verified(x):
    y=float(x.mid())
    if not abs(x-arb(y)) < arb('3e-15'):
        raise ValueError((x,y))
    if abs(x)>arb('1e-25') and not abs(x-arb(y)) < abs(x)*arb('5e-16'):
        raise ValueError((x,y))
    return y

def cache():
    # sin(pi*j/A), cos(pi*(2j+1)/(2N)) via 1 +/- cos = 2 sin^2(...).
    with open('kernel.dat','wb') as fp:
        for seq in [
            ((arb(i)/A).sin_pi() for i in range(A+1)),
            (2*((arb(2*i+1)/(4*N)).sin_pi()**2) for i in range(N)),
            ((-arb(i)/L).exp() for i in range(41*L+1)),
            (((arb(i)/L)/rt).erf()/2+arb(1)/2 for i in range(8*L+1))]:
            array('d',map(verified,seq)).tofile(fp)

def parameters(right,left):
    h=right/4
    if not F(1,20)<=left<right<=F(4,7) or 3*left<2*right:
        raise ValueError((left,right))
    z=[(2*i*num(h)-1).erfinv()*rt for i in range(1,5)]
    e=[(-x*x/2).exp()/(2*arb.pi()).sqrt()/num(h) for x in z]
    for a in range(4):
        for b in range(4):
            for s in (-1,1):
                w=z[a]+s*z[b]
                if not (abs(w)<arb('1e-22') or abs(w)>arb('1e-5')):
                    raise ValueError(w)
    zl=[(2*i*num(left/4)-1).erfinv()*rt for i in (2,4)]
    for w in (2*zl[1],zl[0]+zl[1],zl[0]-zl[1]):
        if not (abs(w)<arb('1e-22') or abs(w)>arb('1e-5')): raise ValueError(w)
    if not all((-v*v/2).exp()<26*num(h) for v in z): raise ValueError(z)
    vals=[num(h),num(left/4),*z,2*e[0]-e[1],3*e[1]/2-e[2],*zl]
    if not all(abs(t)<arb('2.3') for t in z+zl) or not all(0<t<1 for t in vals[6:8]): raise ValueError(vals)
    return [verified(t) for t in vals]

if __name__=='__main__':
    cache()
    right=F(4,7)
    with open('levels.dat','wb') as f:
        while right>F(1,20):
            left=max(right*F(49,50),F(1,20))
            array('d',parameters(right,left)).tofile(f)
            right=left
    print('Kernel and levels ready')
