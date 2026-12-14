"""One-sided BH. Project the anchor onto the cone of alternatives only."""
from flint import arb
from cone import norm, phi, pi, quantiles, rates, ratio, sqrt2

assert __debug__


def projected(t, w5, w4, N=32768):
    q = arb(t)/1000
    assert 0 < q < arb(1)/2
    h = q/6
    z = quantiles(q)
    x = z[0]
    px = phi(x)
    yc = [(y, phi(y)/k) for k,y in enumerate(z[1:],2)]
    assert z[-1] > sqrt2-1
    A, _ = rates(q)
    cases = [(n, arb(w)/1000) for n,w in [(5,w5),(4,w4)] if w is not None]
    w2 = (arb(w4)/1000)**2
    assert 0 < w4 < 1000 and (w5 is None or 0 <= w5 <= w4)
    D = [px/h - py/h for y,py in yc]
    M0 = sum(d*phi(y) for (y,py),d in zip(yc,D))
    tail = norm*sum(x-y for y,_ in yc)
    maxima = {n: arb(0) for n,w in cases}

    def update(left,M):
        for n,w in cases:
            maxima[n] = maxima[n].max((w*w-left).max(0)*M)

    step = pi/(2*N)
    rprev = arb(0)
    cprev = M0
    for sign in (-1,1):
        base1 = sum(px*phi(y) for y,_ in yc)
        base2 = sum(py*phi(y) for y,py in yc)
        integ = arb(0)
        for i in range(1,N):
            r,s = (arb(i)/(2*N)).sin_cos_pi()
            assert sign<0 or z[-1]>r*x
            g1 = sum(px*phi((y-sign*r*x)/s) for y,_ in yc)
            g2 = sum(py*phi(y*(1-sign*r)/s) for y,py in yc)
            integ += base1-g2 if sign<0 else g1-base2
            base1,base2 = g1,g2
            M = integ*step/(r*h)
            if sign<0:
                update(-r,cprev)
                cprev = M
            else:
                excess = tail*(z[-1]/(r*sqrt2)).erfc()/(2*h*s)
                update(rprev,M+excess)
                rprev = r
                if r > w2:
                    break
        if sign<0:
            update(-1,cprev)
        else:
            assert rprev>w2
    for n,w in cases:
        val = maxima[n]/(1-w*w)
        margin = 6-n-n*(A*ratio(w)+(n-1)*val)
        print('q',t,'true',n,'w',w.str(6),'pair',val.str(10),'margin',margin.str(10),flush=True)
        assert margin > 0


if __name__=='__main__':
    for row in [(1,635,795),(5,556,741),(10,509,708),(20,447,665),(25,422,648),
                (40,360,606),(50,323,582),(75,237,529),(100,148,481),(125,35,434),
                (129,10,427),(130,3,425),(150,None,388),(200,None,290),
                (250,None,169),(287,None,25)]:
        projected(*row)


