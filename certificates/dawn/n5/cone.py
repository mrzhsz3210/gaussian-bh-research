"""Sufficient conditions on six-dimensional one-sided Gaussian BH models."""
from flint import arb, ctx

assert __debug__
ctx.prec = 96
sqrt2 = arb(2).sqrt()
norm = 1/(2*arb.pi()).sqrt()
pi = arb.pi()


def phi(x):
    return norm*(-x*x/2).exp()


def quantiles(q):
    return [(1-k*q/3).erfinv()*sqrt2 for k in range(1,7)]


def rates(q):
    z = quantiles(q)
    mean = [6*phi(x)/q/k for k,x in enumerate(z,1)]
    return norm*(mean[0]-mean[-1]),norm*sum(mean[0]-m for m in mean)


def negative(q,N=4096):
    z = quantiles(q)
    assert z[-1]>0
    # Plackett with r=-sin(theta): both individual kernels decrease in theta.
    result = arb(0)
    x = z[0]
    phi0 = phi(x)
    trig = [(arb(i)/(2*N)).sin_cos_pi() for i in range(1,N)]
    for k,y in enumerate(z[1:],2):
        py = phi(y)/k
        head = phi0*phi(y)
        total = arb(0)
        for r,s in trig:
            lower = py*phi(y*(1+r)/s)
            total += (head-lower).max(0)
            head = phi0*phi((y+r*x)/s)
        result += total+head
    return result*3*pi/(q*N)


def ratio(x):
    return x/(1-x*x).sqrt()


if __name__=='__main__':
    # q, mean correction (n=5,4), negative correlation allowance (n=5,4).
    cases = [
        (20,839,2099,207,272), (50,755,1888,150,234),
        (100,684,1711,57,186), (129,656,1642,0,159),
        (200,606,1515,None,92), (287,560,1401,None,0),
        (400,514,1287,None,None), (630,442,1106,None,None)]
    for t,L5,L4,w5,w4 in cases:
        q = arb(t)/1000
        A,B = rates(q)
        M = negative(q) if t<=287 else None
        print('q',t,'A',A.str(10),'B',B.str(10),'M',M.str(10) if M is not None else '-')
        for n,L,w in ((5,L5,w5),(4,L4,w4)):
            m = 6-n
            gap = m-n*A*L/1000
            assert gap>0
            if w is not None:
                gap2 = m-n*((n-1)*M+m*B*ratio(arb(w)/1000))
                assert gap2>0
                print('PASS',n,'gaps',gap.str(6),gap2.str(6))
            else:
                print('PASS',n,'gap',gap.str(6))
    assert ratio(arb(518)/1000)<arb(606)/1000
