"""Independent real-arithmetic review. No numerical integration library.
Gauss--Legendre nodes and weights use Arb at 160 bits.
"""
from flint import ctx,arb
from math import comb
from functools import cache
assert __debug__
ctx.prec=160
rt=arb(2).sqrt()

@cache
def binom(n):
    return [[comb(n-i,t-i) for t in range(i,n+1)] for i in range(n+1)]

def conditional(p,gate):
    # p is indexed from 1 to n+1. Track the count distribution below
    # successive thresholds, removing paths when they first qualify.
    n=len(p)-2
    C=binom(n)
    prev=1
    tail=[arb(0)]*n+[arb(1)]
    score=arb(0)
    for j in range(n+1,0,-1):
        cap=j-int(gate<=j)
        dp=prev-p[j]
        assert dp>0
        powers=[arb(1)]
        for i in range(1,len(tail)):powers.append(powers[-1]*dp)
        new=[]
        for i in range(len(tail)):
            v=sum(c*d*y for c,d,y in zip(C[i],powers,tail[i:]))
            if i>=cap:
                score+=comb(n,i)*p[j]**i*v*i/j
            else:
                new.append(v)
        tail=new
        prev=p[j]
    return score

@cache
def nodes(n):
    return [arb.legendre_p_root(n,i,weight=True) for i in range(n)]

def panel(fun,l,r,deg,radius,bound,width):
    assert l<r
    size=1+int(float((r-l)/width))
    length=(r-l)/size
    rate=length/(2*radius)
    assert 0<rate and rate<1
    val=arb(0)
    for j in range(size):
        mid=l+(j+arb(1)/2)*length
        val+=sum(w*fun(mid+x*length/2) for x,w in nodes(deg))
    err=2*(r-l)*bound*rate**(2*deg)/(1-rate)
    return val*length/2+arb(0,err.upper())

def fixed():
    k=27
    h=arb(1)/(10**6*k)
    a=arb(17)/25
    sig=(1-a*a).sqrt()
    cuts=[None]+[rt*(1-2*j*h).erfinv() for j in range(1,k+1)]
    value=arb(0)
    M=10**6*((1+(k-1)*(a/sig)**2)/2).exp()
    for b in range(2,k+2):
        def f(t):
            p=[None]+[((c-a*t)/(rt*sig)).erfc()/2 for c in cuts[1:]]
            return conditional(p,b)*(-t*t/2).exp()*10**6/(2*arb.pi()).sqrt()
        l=arb(-4) if b==2 else 9-cuts[b-1]
        r=arb(9) if b==k+1 else 9-cuts[b]
        value+=panel(f,l,r,16,1,M,.25)
    print('finite truncated',value.str(23),flush=True)
    assert arb('1.000626333')<value<arb('1.000626335')

def scaled():
    d=arb(47)/10
    k=20
    v=d*d/(k-1)
    step=arb(3)/5
    E=(-arb(22)).exp()+k*(k-1)*((60-arb(k).log()-d*d/2)/(rt*d)).erfc()/2
    M=(64+8/v).exp()
    logs=[None]+[arb(j).log() for j in range(1,k+1)]
    top=bottom=arb(0)
    for i,c in enumerate([1,-8,18,-8,1],-2):
        x=d*d/2+logs[2]+(i-1)*step
        val=arb(0)
        for b in range(2,k+2):
            def f(t):
                p=[None]+[((t+d*d/2-u)/(rt*d)).erfc()/2 for u in logs[1:]]
                return conditional(p,b)*t.exp()
            l=arb(-22) if b==k+1 else x-logs[b]
            r=arb(60) if b==2 else x-logs[b-1]
            val+=panel(f,l,r,26,4,M,1)
        print('iid integral index',i,val.str(20),flush=True)
        w=c*((i*step)**2/(2*v)).exp()
        bottom+=w
        top+=w*(val+arb(0,E.upper()))
    assert bottom>0
    print('scaled weighted average',(top/bottom).str(18),flush=True)
    assert arb('20.00539964')<top/bottom<arb('20.00539970')

if __name__=='__main__':
    fixed()
    scaled()
    print('PASS real quadrature and count propagation')

