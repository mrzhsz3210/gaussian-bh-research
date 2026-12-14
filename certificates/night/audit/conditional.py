"""Independent numerical spot checks using raw ranks and conditional densities."""
from math import inf,pi,sqrt,exp
from scipy.integrate import quad
from scipy.special import ndtr, ndtri

def integrate(fn,l,r):
    z=quad(lambda t: exp(-t*t/2)*fn(t),l,r,epsabs=5e-14,epsrel=1e-12)[0]
    return z/sqrt(2*pi)

def fdp(bins,truth):
    k=max([0]+[j for j,i in enumerate(sorted(bins),1) if i<=j])
    return sum(i<=k for i in bins[:truth])/max(k,1)

def mixed(q,rho):
    x=[-inf]+[ndtri(q*i/6) for i in range(1,7)]+[inf]
    def alt(i):
        return 7 if i<=2 else 4
    total=0
    for i in range(1,8):
        v=[fdp([i,i,j,j,alt(i),alt(j)],4) for j in range(1,8)]
        def row(t):
            F=ndtr([(z-rho*t)/sqrt(1-rho**2) for z in x])
            return sum(a*(b-c) for a,b,c in zip(v,F[1:],F))
        total+=integrate(row,x[i-1],x[i])
    return total

def allnull(q,rho):
    g=[-inf]+[ndtri(q*i/3) for i in range(1,4)]+[inf]
    # Each of the three values is repeated twice. The third is imputed last.
    a=sqrt(1-rho*rho)
    b=rho/(1+rho)
    c=sqrt(1-2*rho*rho/(1+rho))
    total=0
    for i in range(1,5):
        for j in range(1,5):
            k=max([0]+[z for z in range(1,5) if fdp([2*i,2*i,2*j,2*j,2*z,2*z],6)])
            if k==0:continue
            def row(t):
                l,r=(g[j-1]-rho*t)/a,(g[j]-rho*t)/a
                if k==4:return ndtr(r)-ndtr(l)
                return integrate(lambda u:ndtr((g[k]-b*(t+rho*t+a*u))/c),l,r)
            total+=integrate(row,g[i-1],g[i])
    return total

if __name__=='__main__':
    q=.05
    rho=-.46572456498944286463
    for test in [-.95,-.75,-.5,rho,-.4,-.2,0,.2,.5,.8,.95]:
        print('two-plus-two',test,format(mixed(q,test),'.16f'))
    m=mixed(q,rho)
    assert abs(m-.050006749285940845)<2e-13
    m0=allnull(q,0.)
    n=allnull(q,-.18)
    print('three pairs, independent',m0)
    print('three pairs, equicorrelation -0.18',n)
    assert abs(m0-q)<1e-12 and n>.05013682
    print('PASS independent numerical spot checks only')


