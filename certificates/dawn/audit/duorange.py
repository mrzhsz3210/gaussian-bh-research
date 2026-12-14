"""Rigorous two-pair comparison for 1/1000 <= q <= 2/3. See duorange.md."""
from functools import cache
from itertools import product
import numpy as np
from flint import arb, ctx

assert __debug__
ctx.prec = 112
P, Q, N = 2**37, 2**20, 30_000_000
M, R = 128, 16
L = (arb(3)/2).log()
rt = arb(2).sqrt()


def near(x):
    if abs(x) < 1:
        return 0
    a = int(x.mid().floor().unique_fmpz())
    assert abs(x-a) < 2
    return a


def cdf(x):
    return (-x/rt).erfc()/2


def quantile(p):
    return (1-2*p).erfinv()*rt


def prices():
    def f(i,j,x,y):
        r = max(k for k in range(7) if
                2*(i <= k)+2*(j <= k)+(x <= k)+(y <= k) >= k)
        return 120*((i <= r)+(j <= r)) // max(r,1)

    gates = list(product(range(1,8),repeat=2))
    T, W = (np.zeros((8,8), dtype=np.int64) for _ in range(2))
    a = (0,-12,-12,10,0,0,0,0)
    b = (0,60,60,30,30,0,0,0)
    for i,j in product(range(1,8), repeat=2):
        T[i,j] = max(f(i,j,x,y) for x,y in gates)
        W[i,j] = max(f(i,j,x,y)-b[i]-b[j]-(a[i]+a[j])*((x<=3)+(y<=3))
                     for x,y in gates)
    assert 2*T[1:,7].sum() == 380
    assert not W[7].any() and not W[:,7].any()

    def terms(A):
        D = np.diff(np.diff(A[1:,1:],axis=0),axis=1)
        assert (D == D.T).all() and abs(D).sum() <= 210
        return {(i+1,j+1):int(D[i,j])*(1+(i!=j)) for i in range(6)
                for j in range(i,6) if D[i,j]}

    return terms(T),terms(W)


def gate_row(p, knots):
    # F_p(w) is unimodal. Bracket its peak, then enclose it by monotonicity
    # of the two individual terms. The right tail uses the positive term.
    def values(w):
        a, b = -w+L/p, -w
        e = (w*p+p*p/2).exp()
        u, v = cdf(a-p), cdf(b-p)
        return 3*cdf(a)-2*e*u, (cdf(b)-e*v)*22/5, 22*v-10*u

    def peak(left, right):
        for _ in range(22):
            z = (left+right)/2
            d = values(z)[2]
            if d > 0:
                left = z
            else:
                assert d < 0
                right = z
        return values(left)[0]-values(right)[1]

    data = [values(w) for w in knots]
    assert data[0][2] > 0
    out = [data[0][0]-data[0][1]]
    for i, ((a,b,d),(c,e,f)) in enumerate(zip(data, data[1:])):
        if d < 0:
            out.append(a-b)
        elif f > 0:
            out.append(c-e)
        else:
            out.append(peak(knots[i],knots[i+1]))
    out.append(data[-1][0])
    return [near(P*x)+2 for x in out]


def gate_bounds(end):
    x, y = (quantile(arb(end)*k/(6*N)) for k in (2,3))
    gap = x-y
    assert x > y and y > 0 and x < 4
    knots = [arb(i)/R for i in range(-4*R,8*R+1)]
    angles = [arb(i)/(2*M) for i in range(M+1)]
    rows = [[P]*(len(knots)+1)]
    for t in angles[1:M]:
        rows.append(gate_row(t.sin_pi()*L/(t.cos_pi()*gap),knots))
    rows = np.array(rows,dtype=np.int64)
    assert abs(rows).max() <= 4*P
    suf = np.maximum.accumulate(rows[:,::-1],axis=1)[:,::-1]
    tail = np.array([near(P*cdf(-arb(i)/R))+2 for i in range(8*R+1)])
    s = np.array([near(Q*t.sin_pi()) for t in angles])
    c = np.array([near(Q*t.cos_pi()) for t in angles])
    k = np.arange(-4*R,8*R+1,dtype=np.int64)[None,:]
    out = np.zeros(2*M+1,dtype=np.int64)
    for i in range(M):
        j = np.arange(i,M)
        sin2 = np.where(k>=0,s[j,None]-2,s[j+1,None]+2)
        diff = np.maximum(c[i+1]-c[j,None]-4,0)
        w = k*sin2*Q+R*(near(Q*x)-2)*diff
        den = (s[i+1]+2)*Q
        assert den > 0
        index = np.minimum(np.maximum(w,0)//den+4*R+1,len(knots))
        first = np.where(w>0,suf[i,index],suf[i,0])
        # For a very short angle, directly bound the third-bin pass event.
        delta = w-R*Q*(near(Q*gap)+2)
        z = np.minimum(np.maximum(delta,0)//den,8*R)
        first = np.minimum(first,np.where(delta>0,tail[z],P))
        bound = np.maximum((first+rows[j,1:]).max(1),suf[i,0]+rows[j,0])
        out[i+j+2] = np.maximum(out[i+j+2],bound)
    return np.maximum.accumulate(out[::-1])[::-1]


@cache
def angle_table(n):
    mids = [1/(1+(arb(2*i+1)/(2*n)).cos_pi()) for i in range(n)]
    cuts = [(arb(i)/128).cos_pi() for i in range(129)]
    return mids, mids[::-1], cuts


def rectangles(level, n, keys):
    h = arb(level)/(6*N)
    z = [quantile(i*h) for i in range(1,7)]
    u,v,cuts = angle_table(n)
    scale = P/(2*h)
    assert n in (16384,32768) and n%128 == 0
    result = {}
    for i,j in keys:
        x,y = z[i-1],z[j-1]
        a = arb(0) if (i+j)*level == 6*N else (x+y)*(x+y)/4
        b = arb(0) if i == j else (x-y)*(x-y)/4
        # Lower sums are not needed. Round each midpoint and allow two
        # units on the integral. A separate variation budget follows.
        vals = np.array([0]+[near(scale*(-a*t-b*s).exp()) for t,s in zip(u,v)],
                        dtype=np.int64)
        assert abs(vals).max() <= 80*P
        acc = vals.cumsum()
        base = near(P*i*j*h)+(acc[n//2]-acc)//n
        envelope = []
        for k in range(128):
            r = 1+cuts[k] if k<64 else 1
            s = 1-cuts[k+1] if k>=64 else 1
            envelope.append(near(scale*(-a/r-b/s).exp()/n)+2)
        err = 5+np.repeat(envelope,n//128)
        err = np.maximum(np.r_[err,0],np.r_[0,err])
        assert err.min() >= 0 and abs(base).max()+err.max() < 8*P
        result[i,j] = base-err,base+err
    return result


def run():
    T,W = prices()
    keys = sorted(T.keys() | W.keys() | {(3,6),(6,6)})
    q = N//1000
    total = boxes = 0
    while q < 2*N//3:
        start = q
        end = min(5*q//4,2*N//3)
        gates = gate_bounds(end)
        n = 32768 if q < N//50 else 16384
        g = gates[(np.arange(n)*(2*M))//n]
        bot = rectangles(q,n,keys)
        margin = 10**20
        count = 0
        while q < end:
            r = min(end,q+q//(200 if q < N//200 else 100))
            top = rectangles(r,n,keys)
            def upper(table):
                return sum(a*(top[key][1][:-1] if a>0 else bot[key][0][1:])
                           for key,a in table.items())
            limit = 60*int((bot[6,6][0]-2*top[3,6][1]).max())
            cost = int(np.minimum(20*P+upper(T),20*g+upper(W)).max())
            assert cost < limit, (q,r,cost,limit)
            margin = min(margin,limit-cost)
            q,bot = r,top
            count += 1
        print('PASS',start,end,'n',n,'slabs',count,'margin',margin,flush=True)
        total += count
        boxes += count*n
    assert q == 2*N//3
    print('PASS denominator',N,'slabs',total,'angle cells',boxes)


if __name__ == '__main__':
    run()
