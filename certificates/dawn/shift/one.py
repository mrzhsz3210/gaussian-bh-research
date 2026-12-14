"""A one-signal witness in dimension 20. Only real probabilities are used.
Acb integrates analytic continuations on intervals of constant gate status.
"""
from math import comb
from flint import arb,acb,ctx
assert __debug__
ctx.prec=144
n=19
K=n+1
D=arb(47)/10
tau=D*D/n
step=arb(3)/5
x0=D*D/2+arb(2).log()-step
logr=[None]+[arb(r).log() for r in range(1,K+1)]
sqrt2=arb(2).sqrt()
den=D*sqrt2
tail=(-arb(22)).exp()+n*K*((60-logr[K]-D*D/2)/den).erfc()/2
assert tail<arb('3e-10')

def callback(b):
    last=K if b<=K else n
    m=[r-int(r>=b) for r in range(last+1)]
    coeff=[[(k,m[k]-m[r],comb(n-m[r],m[k]-m[r])) for k in range(r+1,last+1)] for r in range(last+1)]
    cost=[None]+[arb(m[r])*comb(n,m[r])/r for r in range(1,last+1)]
    shift=[None]+[(a-D*D/2)/den for a in logr[1:last+1]]
    def f(u,analytic):
        z=u/den
        pw=[None]
        for a in shift[1:]:
            # use the lower tail directly, avoiding cancellation
            p=(z-a).erfc()/2
            v=[acb(1),p]
            for j in range(2,n+1):v.append(v[-1]*p)
            pw.append(v)
        H=[1]*(last+1)
        total=0
        for r in range(last,0,-1):
            H[r]=1-sum(c*pw[k][e]*H[k] for k,e,c in coeff[r])
            total+=cost[r]*pw[r][m[r]]*H[r]
        return total*u.exp()
    return f

def integrate(b,l,r):
    assert l<r
    tol=arb('1e-11')
    z=acb.integral(callback(b),l,r,rel_tol=tol,abs_tol=tol)
    assert z.is_finite() and z.imag.contains(0), (b,l,r,z)
    return z.real

def shifted(x):
    # first eligible rank b in 2,...,K. Rank 1 with no null has FDP zero.
    value=integrate(K+1,arb(-22),x-logr[K])
    for b in range(K,2,-1):
        value+=integrate(b,x-logr[b],x-logr[b-1])
    value+=integrate(2,x-logr[2],arb(60))
    return value+arb(0,tail.upper())

def main():
    top=arb(0)
    bottom=arb(0)
    for i,w in zip(range(-2,3),(1,-8,18,-8,1)):
        weight=w*((i*step)**2/(2*tau)).exp()
        value=shifted(x0+i*step)
        assert value.rad()<arb('1e-6')
        print('i',i,'weight',weight.str(14),'integral',value.str(15),flush=True)
        top+=weight*value
        bottom+=weight
    assert bottom>0
    average=top/bottom
    print('weighted mean',average.str(15),'relative', (average/K).str(15))
    assert average>arb('20.005')
    print('PASS')
if __name__=='__main__':main()

