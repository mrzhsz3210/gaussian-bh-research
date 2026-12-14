"""Gaussian dilation: interval proof of near-center comparison, K=6."""
from fractions import Fraction as F
from itertools import product
from flint import arb, ctx

assert __debug__
ctx.prec = 112
root2 = arb(2).sqrt()
phi0 = 1/(2*arb.pi()).sqrt()
a = F(498,10000)
b = F(502,10000)
q0 = F(1,20)
lo = F(153,1000)
hi = F(27,100)
base = F(5014534,10**8)


def ball(x):
    return arb(x.numerator)/x.denominator


def z(t,q):
    return (1-ball(t*q/3)).erfinv()*root2


def phi(x):
    return phi0*(-x*x/2).exp()


def score(n,c,q,N=1024):
    m = n-1
    def parts(t):
        x = z(t,q)
        y = ball(c)+n-x*x
        if y<0:
            return arb(0),m-y
        assert y>0
        if m==4:
            u = y/2
            e = (-u).exp()
            cdf = 1-e*(1+u)
            bigger = cdf-e*u*u/2
        else:
            assert m==3
            v = y.sqrt()
            e = phi(v)*v*2
            cdf = (v/root2).erf()-e
            bigger = cdf-e*y/3
        return y*cdf-m*bigger,m*(1-bigger)-y*(1-cdf)
    # The lower penalty uses right endpoints and the upper uses left endpoints.
    lower = arb(0)
    sublo = arb(0)
    subhi = arb(0)
    x = z(F(1,N),q)
    upper = arb(n)/N+6*x*phi(x)/ball(q)
    for i in range(1,6*N+1):
        loss,gain = parts(F(i,N))
        lower += loss/(((i-1)//N+1)*N)
        if i<=N:
            sublo += gain/N
        if i<N:
            subhi += loss/N
        if i<6*N:
            upper += gain/((i//N+1)*N)
    return n*(lower-sublo/6)/6,n*(upper-subhi/6)/6


def upper_loss(n):
    v={}
    for k in range(3,7):
        x=z(k,a)
        diff=ball(hi)*x*phi(x)*6/(k*ball(a))-1
        v[k]=F(int((diff*10000).max(0).ceil().unique_fmpz()),10000)
    m=6-n
    traces={}
    for d in range(1,m+1):
        for plus in (True,False):
            steps=[]
            for k,s,r0,g in product(range(3,7),range(1,n),range(m+1),range(1,m+1)):
                if not (r0<=g<=d and s+1+g<=k<=n+g and k>d): continue
                r=s+r0
                if g*r<=k*r0: continue
                weight=v[k]*(g-F(k*r0,r))/s
                if not weight: continue
                p=(z(r,b)**2-z(k,b)**2)/2
                lim=F(int((p.sqrt().erfc()*50000).ceil().unique_fmpz()),100000) if plus else b*r/6
                steps.append((lim,weight))
            knots=sorted({F(0)}|{p for p,w in steps})
            traces[d,plus]=sum((q-p)*max(w for t,w in steps if t>=q)for p,q in zip(knots,knots[1:]))
    p=sum(traces[d,True] for d in range(1,m+1))
    h=sum(traces[d,False] for d in range(1,m+1))

    return max(F(n,6)*((n-1-N)*p+N*(h+m*max(v.values())*b)) for N in range(n))


def verify():
    for n,c,d,U,D in [(5,F(45,10),F(37,10),F(47989,960000),F(3386,10000)),
                      (4,F(54,10),F(31,10),F(180223,3600000),F(46,100))]:
        assert 0<lo*c<1 and 0<hi*d<1
        # Negative FDP jumps are impossible at ranks k=1,2.
        low_loss,high_gain = arb(0),arb(0)
        for k in range(1,7):
            x,X = z(k,b),z(k,a)
            rate_min,rate_max = 6*x*phi(x)/(k*ball(b)),6*X*phi(X)/(k*ball(a))
            assert rate_min<rate_max
            assert 1-ball(lo)*rate_max>0
            if k>=3:
                low_loss = low_loss.max(1-ball(lo)*rate_min)
            count = (7-k)/(1-ball(b)*k/6)
            high_gain += (1-ball(hi)*rate_min).max(0)*count*min(n,k)/6
        low_pen = score(n,c,b)[0]
        high_pen = score(n,d,a)[1]
        high_loss = ball(upper_loss(n))
        ll = ball(lo)*low_pen+low_loss*ball(D)
        hh = ball(hi)*high_pen+high_loss+high_gain
        left = ll-ball(lo*c*U/q0)
        right = ball(hi*d*U/q0)+hh*ball(b/q0)
        print('n',n,'low',low_pen.str(9),low_loss.str(9),ll.str(9),left.str(9))
        print('n',n,'high',high_pen.str(9),high_loss.str(9),high_gain.str(9),hh.str(9),right.str(9))
        p,r = (181,139) if n==5 else (100,95)
        dl,dr = F(p,10**6),F(r,10**6)
        assert a <= q0-dl and q0+dr <= b
        gaps = (ball(base-U)-(left+arb(100667)/100000)*ball(dl),
                ball(base-U)-(right-arb(10065)/10000)*ball(dr))
        assert base>U and min(gaps)>0
        print('PASS',n,q0-dl,q0+dr,'gaps',*(g.str(8) for g in gaps))


if __name__=='__main__':
    verify()
