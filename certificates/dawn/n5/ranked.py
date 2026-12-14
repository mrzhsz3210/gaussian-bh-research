"""Uniform six-dimensional bounds with a Gaussian rank argument."""
from flint import arb
from cone import norm, phi, quantiles, ratio, sqrt2

assert __debug__


def cdf(x):
    return (-x/sqrt2).erfc()/2


def bounds(q, n, w, N=512, T=40):
    w2 = w*w
    h = q/6
    z = quantiles(q)
    assert z[-1]>sqrt2-1
    mean = [phi(y)/(k*h) for k,y in enumerate(z,1)]
    D = [norm*(mean[0]-mu) for mu in mean]
    R = ratio(w)
    sd = (1-w2*w2).sqrt()
    # d = number of adverse truth companions with nonpositive shift covariance.
    cost = [R*D[-1]]*n
    for d in range(1,n):
        base = 6-d
        cost[d] = R*D[base-1]
        for k in range(base+1,7):
            y = z[k-2]
            delta = mean[k-2]-y
            bound = arb(0)
            for l in range(k,7):
                coeff = 1/arb(l-base)-(1/arb(l-base+1) if l<6 else 0)
                bound += coeff*(cdf((w2*y-z[l-1])/sd)+norm*w2*delta/sd)
            cost[d] += R*(D[k-1]-D[k-2])*(d*bound).min(1)
    neg = []
    for i in range(N):
        b = -arb(i)/N
        a = -arb(i+1)/N
        p = 1/(1-b*b).sqrt()
        neg.append((b,p,p*(w2-a)/(1-w2),-p*a))
    pos = []
    for i in range((N+1)//2):
        b = w2*(i+1)/((N+1)//2)
        a = w2*i/((N+1)//2)
        p = 1/(1-b*b).sqrt()
        pos.append((b,p,p*(w2-a)/(1-w2)))
    # Return L, U (all adverse peers), L0, U0 (remaining peers).
    def majorants(y,s,sp):
        L,U,L0,U0 = (arb(0) for _ in range(4))
        for b,p,coef,small in neg:
            a = (y-b*s)*p
            f = phi(a)
            g = f/cdf(a)
            L = L.max(coef*f)
            U = U.max(coef*g)
            L0 = L0.max(small*f)
            U0 = U0.max(small*g)
        if sp is None:
            L = L.max(norm*w2/(sd*(1-w2)))
        else:
            for b,p,coef in pos:
                a = (y-b*sp)*p
                L = L.max(coef*phi(a.max(0)))
                U = U.max(coef*phi(a)/cdf(a))
        return L,U,L0,U0

    for l in range(2,7):
        y = z[l-1]
        total = arb(0)
        sp = None
        jp = arb(0)
        for i in range(1,2*T+1):
            t = (arb(i)/T)**2 if i<=T else 1+arb(i-T)*(l-1)/T
            s = sqrt2*(1-2*t*h).erfinv()
            j = phi(s)/h-t*s
            mass = (j-jp)*(l-1)/l if i<=T else sp-s-(j-jp)/l
            assert mass>0
            total += mass
            L,U,L0,U0 = majorants(y,s,sp)
            c = 7-l
            for d in range(n):
                raw = d*L+(n-1-d)*L0
                if sp is not None:
                    raw = raw.min(min(c,d)*U+max(c-d,0)*U0)
                cost[d] += mass*raw
            sp,jp = s,j
        assert total.overlaps(D[l-1]/norm)
    return cost


def check(t,n,b,N=512,T=40):
    prices = bounds(arb(t)/1000,n,arb(b)/1000,N,T)
    val = arb(0)
    for cost in prices:
        val = val.max(cost)
    margin = 6-n-n*val
    print(t,n,b,*(x.str(6) for x in prices),'margin',margin.str(9),flush=True)
    assert margin>0


if __name__=='__main__':
    for t,b5,b4 in [(10,600,745),(20,550,710),(50,450,640),(100,316,550),
                     (130,235,505),(150,178,475),(170,110,None),(180,64,None),
                     (190,10,None),(193,1,None),(200,None,395),(250,None,310),(287,None,230),
                     (320,None,140),(335,None,80)]:
        for n,b in ((5,b5),(4,b4)):
            if b is not None:
                check(t,n,b)


