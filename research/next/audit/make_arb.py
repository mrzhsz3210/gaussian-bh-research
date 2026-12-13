"""Arb inputs for the integer audit. Run with python-flint and no -O."""
from array import array
from fractions import Fraction
from flint import arb, ctx
from multiprocessing import Pool

assert __debug__
ctx.prec = 112
A, N, L = 4096, 131072, 16384
P, Q = 2**30, 2**27
rt = arb(2).sqrt()
zero = arb(0)


def near(x):
    j = int((x + arb(1)/2).mid().floor().unique_fmpz())
    assert abs(j-x) < 1
    return j


def num(t):
    return arb(t.numerator)/t.denominator


def phi(x):
    return (1+(x/rt).erf())/2


def common():
    s = [(arb(i)/A).sin_pi() for i in range(A+1)]
    d = [near(x*Q) for x in s]
    for i in range(8*L+1):
        d.append(near(P*phi(arb(i)/L)))
    assert P*(1-phi(arb(8))) < 1
    return d


def init():
    global den, cot
    den = [1/(1-(arb(2*i+1)/(2*N)).cos_pi()) for i in range(N)]
    cot = [(arb(i)/A).cot_pi()/2 for i in range(1,A//2)]


def increments(u, v, start, factor):
    p, m = (u+v)*(u+v)/4, (u-v)*(u-v)/4
    for a in range(start, N, N//A):
        s = zero
        for t in range(a, a+N//A):
            s += (-p*den[N-1-t] - m*den[t]).exp()
        yield factor*s


def level(args):
    idx, left, right = args
    r, l = num(right)/4, num(left)/4
    z = [(2*i*r-1).erfinv()*rt for i in range(1,5)]
    y, w = [(2*i*l-1).erfinv()*rt for i in (2,4)]
    assert all(abs(t) < arb('2.3') and (-t*t/2).exp() < 26*r for t in z)
    # Lower bound with exactly one charge for bounded variation.
    t = 4*l - arb(3)/(2*N)
    goal = near(P*4*l/r)-1
    delta = arb(1)/(2*N)
    for u, v in zip(increments(y,w,N//2,delta), increments(w,w,N//2,delta)):
        t += 2*u-v
        goal = max(goal, near(P*t/r)-1)
    d = [idx,goal,near(P/r)] + [near(Q*t) for t in z]
    e = [(-t*t/2).exp()/(2*arb.pi()).sqrt()/r for t in z]
    for gap in [2*e[0]-e[1], 3*e[1]/2-e[2]]:
        assert 0 < gap < 1
        d.append(P)
        d.extend(min(P,near(P*(2*phi(gap*x)-1))+1) for x in cot)
        d.append(0)
    for i in range(4):
        for j in range(i,4):
            c = arb(i+1)*P
            d.append((i+1)*P)
            for inc in increments(z[i],z[j],0,P/(2*r*N)):
                c -= inc
                d.append(min(d[-1],near(c)))
                assert abs(d[-1]-c) < 1
    return array('q', d)


def levels():
    t = Fraction(4,7)
    for i in range(1,122):
        s = max(t*Fraction(49,50),Fraction(1,20))
        assert 2*t/3 <= s < t
        yield (i,s,t)
        t = s
    assert t == Fraction(1,20)


if __name__ == '__main__':
    with open('arb_inputs.bin','wb') as fp, Pool(3,initializer=init) as workers:
        array('q',common()).tofile(fp)
        for result in workers.imap(level,levels()):
            result.tofile(fp)
            fp.flush()
            print(result[0],result[1],flush=True)

