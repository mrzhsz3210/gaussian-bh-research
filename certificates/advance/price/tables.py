"""Certified bivariate Gaussian and helper tables. Extends next/audit/make_arb.py."""
from array import array
from flint import arb, ctx

assert __debug__
ctx.prec=96
A,N,L=16384,65536,65536
P,Q,E=2**30,2**27,2**11
rt=arb(2).sqrt()
zero=arb(0)

def near(x):
    j=int((x+arb(1)/2).mid().floor().unique_fmpz())
    assert abs(j-x)<1
    return j

def phi(x):
    return (1+(x/rt).erf())/2

def common():
    s=[(arb(i)/A).sin_pi() for i in range(A+1)]
    d=[near(x*Q) for x in s]
    for i in range(8*L+1):
        d.append(near(P*phi(arb(i)/L)))
    assert P*(1-phi(arb(8)))<1
    return d

def init():
    global den
    den=[1/(1-(arb(2*i+1)/(2*N)).cos_pi()) for i in range(N)]

def increments(u,v,start,factor):
    p,m=(u+v)*(u+v)/4,(u-v)*(u-v)/4
    for a in range(start,N,N//A):
        s=zero
        for t in range(a,a+N//A):
            s+=(-p*den[N-1-t]-m*den[t]).exp()
        yield factor*s

def error(u,v,r):
    a,b=(u+v)*(u+v)/8,zero if u is v else (u-v)*(u-v)/8
    if a<arb('1e-20') and b<arb('1e-20'):
        assert u==v==0
        return zero
    def slope(t):
        if t<arb('1e-20'):
            assert t==0
            return zero
        return t.sqrt()+1/t.sqrt()
    g=slope(a).max(slope(b))
    deriv=arb.pi()*(-(a+b)).exp()*g/(4*r)
    return 10*deriv/(8*N*N)

def level():
    r=arb(1)/100
    z=[(2*i*r-1).erfinv()*rt for i in range(1,6)]
    assert all(abs(t)<arb('2.4') for t in z)
    d=[near(Q*t) for t in z]
    for i in range(5):
        for j in range(i,5):
            assert error(z[i],z[j],r)*P+2<E,(i,j,str(r),str(error(z[i],z[j],r)))
            c=arb(i+1)*P
            d.append((i+1)*P)
            for inc in increments(z[i],z[j],0,P/(2*r*N)):
                c-=inc
                d.append(min(d[-1],near(c)))
                assert abs(d[-1]-c)<1
    co=[(arb(k)/A).cos_pi() for k in range(A+1)]
    for i in range(5):
        for j in range(i,5):
            a=(z[i]+z[j])*(z[i]+z[j])/4
            b=(z[i]-z[j])*(z[i]-z[j])/4 if i!=j else zero
            assert a>0
            for t in range(A):
                hi,lo=co[t:t+2]
                m=zero if t==A-1 or t==0 else 50*(-a/(1+lo)-b/(1-hi)).exp()
                M=50*(-a/(1+hi)-b/(1-lo)).exp()
                d.extend((max(0,near(65536*m)-1),near(65536*M)+1))
    return array('q',d)

if __name__=='__main__':
    init()
    with open('inputs.bin','wb') as fp:
        array('q',common()).tofile(fp)
        level().tofile(fp)
    print('PASS h=0.01', A,N,L,P,Q,E)



