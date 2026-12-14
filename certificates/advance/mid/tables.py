"""Certified bivariate Gaussian and helper tables. Extends next/audit/make_arb.py."""
from array import array
from fractions import Fraction
from multiprocessing import Pool
from flint import arb, ctx

assert __debug__
ctx.prec=96
A,N,L=4096,16384,16384
P,Q,E=2**30,2**27,2**16
rt=arb(2).sqrt()
zero=arb(0)

def near(x):
    j=int((x+arb(1)/2).mid().floor().unique_fmpz())
    assert abs(j-x)<1
    return j

def num(t):
    return arb(t.numerator)/t.denominator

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
    global den,cot
    den=[1/(1-(arb(2*i+1)/(2*N)).cos_pi()) for i in range(N)]
    cot=[(arb(i)/A).cot_pi()/2 for i in range(1,A//2)]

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

def level(args):
    idx,left,right=args
    r,l=num(right)/5,num(left)/5
    assert 4*l>=3*r
    z=[(2*i*r-1).erfinv()*rt for i in range(1,6)]
    y,v,w=[(2*i*l-1).erfinv()*rt for i in (2,3,5)]
    assert all(abs(t)<arb('2.4') for t in z)
    t=5*l-arb(3)/(2*N)
    goal=near(P*5*l/r)-1
    delta=arb(1)/(2*N)
    for a,b,c in zip(increments(y,w,N//2,delta),increments(v,w,N//2,delta),increments(w,w,N//2,delta)):
        t+=a+b-c
        goal=max(goal,near(P*t/r)-1)
    d=[idx,goal,near(P/r)]+[near(Q*t) for t in z]
    e=[(-t*t/2).exp()/(2*arb.pi()).sqrt()/r for t in z]
    for gap in [2*e[0]-e[1],2*e[1]-e[0]-e[2],4*e[2]/3-e[3]]:
        assert 0<gap<2
        d.append(P)
        d.extend(min(P,near(P*(2*phi(gap*x)-1))+1) for x in cot)
        d.append(0)
    for i in range(5):
        for j in range(i,5):
            assert error(z[i],z[j],r)*P+2*A<E,(i,j,str(r),str(error(z[i],z[j],r)))
            c=arb(i+1)*P
            d.append((i+1)*P)
            for inc in increments(z[i],z[j],0,P/(2*r*N)):
                c-=inc
                d.append(min(d[-1],near(c)))
                assert abs(d[-1]-c)<1
    return array('q',d)

def levels():
    t=614000
    idx=0
    while t>50000:
        step=20 if t>=400000 else 15 if t>=290000 else 12 if t>=180000 else 10
        left=max(50000,t*(1000-step)//1000)
        idx+=1
        yield idx,Fraction(left,10**6),Fraction(t,10**6)
        t=left
if __name__=='__main__':
    rows=list(levels())
    with open('inputs.bin','wb') as fp,Pool(3,initializer=init) as workers:
        array('q',[len(rows)]+common()).tofile(fp)
        for result in workers.imap(level,rows):
            result.tofile(fp)
            fp.flush()
            print(result[0],result[1],flush=True)


