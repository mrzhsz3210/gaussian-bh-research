"""Six one-sided tests, only an upper bound on true-true correlations."""
from itertools import combinations, combinations_with_replacement, product
from math import comb
from flint import arb, ctx

assert __debug__
ctx.prec = 112
M, N = 1024, 96
rt = arb(2).sqrt()
p0 = 1/(2*arb.pi()).sqrt()


def quantile(p):
    return (2*p).erfcinv()*rt


def density(p):
    if p == 0:
        return arb(0)
    z = quantile(p)
    return p0*(-z*z/2).exp()


def prices(k):
    def f(t,g):
        r = max((j for j,u in enumerate(sorted(t+g),1) if u<=j), default=0)
        return 60*sum(i<=r for i in t)//max(r,1)

    def charge(t):
        return sum(C[p] for j in range(2,len(t)+1) for p in combinations(t,j))

    C = {}
    sums, peaks = {}, {}
    for n in range(2,7-k):
        for t in combinations_with_replacement(range(1,7),n):
            extra = max(f(t,g)-sum(f((i,),g) for i in t)
                        for g in product(range(1,8),repeat=k))
            C[t] = 0
            C[t] = max(0,extra-charge(t))
            assert not C[t] or t[-1] <= n+k
        vals = [C[tuple(sorted(t))] for t in product(range(1,7),repeat=n)]
        sums[n], peaks[n] = sum(vals), max(vals)

    # A second computation uses rank counts and all seven bins.
    cases = 0
    for t in combinations_with_replacement(range(1,8),6-k):
        add = charge(tuple(i for i in t if i<=6))
        for g in product(range(1,8),repeat=k):
            def fp(v):
                r = max(j for j in range(7) if sum(i<=j for i in v+g)>=j)
                return 60*sum(i<=r for i in v)//max(r,1)
            assert fp(t) <= add+sum(fp((i,)) for i in t)
            cases += 1
    print('prices',k,sums,peaks,'checks',cases)
    return C,sums,peaks


def gate(k,h,w):
    d = 6-k
    # Integrated upper tail of the cost, above a chosen truncation s.
    lines = []
    for i in range(k*N//(k+1)+1):
        s = arb(i)/N
        cost = arb(0)
        for j in range(2,k+2):
            if i*j < N*(j-1):
                cost += (j*density(h)-(j-1)*density(j*h*s/(j-1))
                         -density(j*h*(1-s)))/(j*h)
        lines.append((s,p0*cost))
    c = lines[0][1]
    # Right endpoint of an x interval, x the squared negative correlation.
    F, D = {}, {}
    best = arb(0)
    for i in reversed(range(M)):
        lo = 1-(arb(i+1)/M)**2
        hi = 1-(arb(i)/M)**2
        if i:
            t = hi.sqrt()*M/i
            F[i] = min((s+b*t).upper() for s,b in lines)
            delta = c*hi.sqrt()/((arb(i)/M)*(1+arb(i)/M))
        else:
            F[i] = lines[-1][0]
        if i < M-1:
            other = (F[i]-c*lo.sqrt()).max(0)/lo
            delta = delta.min(other) if i else other
        best = best.max(delta)
        D[i] = best

    worst = arb(0)
    for i in range(M):
        lo = 1-(arb(i+1)/M)**2
        hi = 1-(arb(i)/M)**2
        b = arb(d-1).sqrt()*w*hi.sqrt()
        b = (b+(1+(d-2)*w).sqrt()*(i+1)/M)**2
        b = b.min(1+(d-1)*w-lo)
        j = i
        if b < hi:
            j = int((M*(1-b).sqrt()).lower().floor().unique_fmpz())
            assert j >= i and 1-(arb(j)/M)**2 >= b
        total = F[i]+c*((d-1)*b).sqrt()+b*D[j]
        worst = worst.max(total)
    return worst


def overlap(k,h,w,data):
    C,sums,peaks = data
    d = 6-k
    assert quantile(6*h)>1
    if w == 0:
        return sum(comb(d,n)*sums[n]*h**(n-1)/60 for n in sums)

    def tail(p,H):
        return (quantile(p)/(2*H).sqrt()).erfc()/2

    L = [arb(0)]+[tail(i*h,1+w) for i in range(1,7)]
    B = [b-a for a,b in zip(L,L[1:])]
    val = sum(C[tuple(sorted((i,j)))]*B[i-1]*B[j-1]
              for i,j in product(range(1,7),repeat=2))
    val *= comb(d,2)*((1+w)/(1-w)).sqrt()
    for n in range(3,d+1):
        H = 1+(n-1)*w
        val += (comb(d,n)*peaks[n]*tail((n+k)*h,H)**n
                *((H/(1-w))**(n-1)).sqrt())
    return val/(60*h)


def run():
    for k,rows in [(1,[(85,0),(50,60),(20,180),(10,250),(5,300),(1,380)]),
                   (2,[(100,0),(50,80),(20,165),(10,220),(5,260),(1,330)])]:
        data = prices(k)
        for Q,W in rows:
            h,w = arb(Q)/6000,arb(W)/1000
            G,H = gate(k,h,w),overlap(k,h,w,data)
            def upper(x):
                return int((x*10**6).upper().ceil().unique_fmpz())
            g,a = upper(G),upper(H)
            margin = k*10**6-k*g-a
            print('k',k,'q*1000',Q,'w*1000',W,'gate',g,'multi',a,'margin',margin)
            assert margin>0


if __name__ == '__main__':
    run()
