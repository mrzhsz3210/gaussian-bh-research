"""Upper bound for one negative true companion under the path lemma."""
from flint import arb, ctx

assert __debug__
ctx.prec = 96
N = M = 192
rt = arb(2).sqrt()
norm = 1/(2*arb.pi()).sqrt()


def x(p):
    return -rt*(2*p).erfcinv()


def cdf(t):
    return (-t/rt).erfc()/2


def limits(Q):
    h = arb(Q)/6000
    y = [None]+[x(h*l) for l in range(1,7)]
    assert y[6]<0
    D = [norm*(-z*z/2).exp()/(h*l) for l,z in enumerate(y[1:],1)]
    B = norm*sum(D[0]-m for m in D)
    cuts = []
    for i in range(1,N):
        s = arb(5*i)/(6*N)
        for l in range(2,7):
            if 5*i*l>=6*N*(l-1):
                continue
            a,b = x(l*h*s/(l-1)),x(l*h*(1-s))
            assert a<b<0
            c = x((l+1)*h*s/l) if l<6 else None
            if l<6:
                assert c<a and y[l+1]-y[l]>a-c
            cuts.append((l,a,b,c))

    best = arb(0)
    for i in range(M):
        r,t = arb(i)/M,arb(i+1)/M
        sigma = (1-r*r).sqrt()
        head = cdf(y[6]*(1+r)/sigma)
        if i==M-1 or 5*head<6*best:
            best = best.max(5*head/6)
            continue
        tau = (1-t*t).sqrt()
        val = head
        for l,a,b,c in cuts:
            top = (y[l]+r*b)/sigma
            length = (b-a)*t/tau
            if l<6:
                top = top.min((y[l+1]+r*c)/sigma)
                length = length.min((y[l+1]-y[l]+r*(c-a))/tau)
            assert length>0 and top<0
            val += cdf(top)-cdf(top-length)
        best = best.max(5*val/(6*N))
    return best,B


def run():
    for Q in (20,35,50,100,160,200,260,300,380):
        cost,B = limits(Q)
        def up(v):
            return int((10**6*v).upper().ceil().unique_fmpz())
        print('Q',Q,'C',up(cost),'B',up(B),flush=True)
        rows = []
        for k in (1,2):
            d = 6-k
            for p in range(k+1):
                budget = k-d*(d-1)*cost-arb(5*p)/6
                if budget<0:
                    continue
                assert budget>0
                u = budget/((d*k-p)*B)
                w = int((1000*u/(1+u*u).sqrt()).lower().floor().unique_fmpz())
                assert budget>(d*k-p)*B*w/arb(1000**2-w*w).sqrt()
                rows.append((k,p,w))
        print('PASS',rows,flush=True)


if __name__=='__main__':
    run()
