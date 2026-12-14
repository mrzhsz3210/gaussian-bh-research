"""Simes lower bounds for five Gaussian nulls with common correlation -1/7."""
from itertools import combinations, combinations_with_replacement
from math import prod
from flint import arb, acb, ctx

ctx.prec=112
rho=-arb(1)/7
def tail(x):
    return (x/arb(2).sqrt()).erfc()/2

def rectangle(h,z,*indices):
    a=[z[i] for i in indices]
    def derivative(t,analytic):
        d=1-t*t
        def term(i,j):
            v=(-(a[i]**2+a[j]**2-2*t*a[i]*a[j])/(2*d)).exp()
            if len(a)==3:
                m=t*(a[i]+a[j])/(1+t)
                s=((1-t)*(1+2*t)/(1+t)).sqrt(analytic=analytic)
                v*=tail((a[3-i-j]-m)/s)
            return v
        return sum(term(i,j) for i,j in combinations(range(len(a)),2))/d.sqrt(analytic=analytic)
    return prod(indices)*h**len(indices)+acb.integral(derivative,0,rho).real/(2*arb.pi())

def check():
    def pair(i,j):
        return int(max(i,j)<=2)-int(i<=1 and j<=2)-int(i<=2 and j<=1)
    def triple(a):
        return int(max(a)<=3)*(1-a.count(1)-sum(pair(*p) for p in combinations(a,2)))
    count=0
    for b in combinations_with_replacement(range(1,7),5):
        f=int(any(i<=j for j,i in enumerate(b,1)))
        g=b.count(1)+sum(pair(*p) for p in combinations(b,2))+sum(triple(a) for a in combinations(b,3))
        assert f>=g-3*sum(max(a)<=3 for a in combinations(b,4))
        count+=1
    print('PASS',count,'sorted states')

def bound(q):
    h=q/5
    z=[None]+[(2*i*h).erfcinv()*arb(2).sqrt() for i in (1,2,3)]
    def C(*indices):return rectangle(h,z,*indices)
    pair=C(2,2)-2*C(1,2)
    triple=C(3,3,3)-3*C(1,3,3)-3*C(2,2,3)+6*C(1,2,3)
    s=1+3*rho
    loss=15*(s/z[3])**4*(-2*z[3]**2/s).exp()/((2*arb.pi())**2*(s*(1-rho)**3).sqrt())
    print('pair',pair.str(20),'triple',triple.str(20),'loss',loss.str(20))
    return q+10*(pair+triple)-loss

if __name__=='__main__':
    assert __debug__ and 1+4*rho>0
    check()
    for q,target in [('0.049975','0.05012098'),('0.05','0.05014615'),('0.050007','0.05015320')]:
        v=bound(arb(q))
        assert v>arb(target)
        print('PASS s_5('+q+') >=',v.str(20),'>',target)
