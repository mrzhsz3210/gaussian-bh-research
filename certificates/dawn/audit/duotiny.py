"""Certificates for the two-pair problem below 0.001. See duotiny.md."""
from fractions import Fraction as F
from functools import cache
from itertools import combinations_with_replacement, product
import numpy as np
from flint import arb, ctx

assert __debug__
ctx.prec = 144
rt = arb(2).sqrt()
L = (arb(3)/2).log()
root = (2*arb.pi()).sqrt()
S = 2**20
D = 4096


def ball(x):
    return arb(x.numerator)/x.denominator


def tail(x):
    return (x/rt).erfc()/2


def phi(x):
    return (-x*x/2).exp()/root


def near(a):
    x = int(a.mid().floor().unique_fmpz())
    assert abs(a-x)<2
    return x


def constants():
    assert 3*tail(arb('3.4')) > arb('0.001')
    assert L < arb('0.406') and arb(3).log()<arb('1.1') and arb(2).log()<arb('0.7')
    assert arb('0.91') < 9*L/4 < arb('0.913')
    x = arb(10)/3
    moment = x*x*(1+x*x-x*phi(x)/tail(x))
    assert moment>arb('1.21')
    for k in range(140,200):
        a,b = F(k,100),F(k+1,100)
        y = F(17,5)**2
        assert 1+F(9,10)/a**2+1/(a**2+F(9,10)) < 2*(1+1/(y+2))/(1+b*b/y)
    assert 1-arb('2.3')*(tail(arb(-5))-(-7+arb('0.98')).exp()*tail(arb('-3.6'))) < -1
    assert 2*(-arb('1.7')*arb('1.4')).exp() < arb(1)/3
    assert tail(arb(-1))-phi(arb(0))/20 > arb('0.82')
    assert (L-4).exp() < arb('0.03')
    assert (arb('1.54')*401/400).exp() < 5
    assert 1-2*arb('0.4')>arb('0.19')
    assert tail(arb(8)) < tail(arb(-1))/1000
    for a,b in (('0.25',14),('0.9',4)):
        x = arb(a)
        assert 2*(arb('0.913')/x+arb('2.5')/(1+x)**3)+arb('2.5')*arb('0.913')/(x*arb(1).exp()) < b
    u = 4/arb('0.91')-1/arb('1.003')
    assert (4-arb('0.91')*u)*(arb('1.003')*u).exp() < 30
    print('PASS normal and rational constants')


def tables():
    bins = range(1,8)
    t = np.zeros((7,7),dtype=np.int64)
    g = (60,60,30,30,0,0,0)
    masks = [np.arange(6)<np.array(n)[:,None]
             for n in combinations_with_replacement(range(7),6)]
    for k in (23,24,25):
        # Use 120 times FDP and twice the residual prices.
        w = np.zeros_like(t)
        for i,j in product(bins,repeat=2):
            vals = []
            for x,y in product(bins,repeat=2):
                p = sorted((i,i,j,j,x,y))
                r = max((d for d,v in enumerate(p,1) if d>=v),default=0)
                f = 240*((i<=r)+(j<=r))//max(r,1)
                t[i-1,j-1] = max(t[i-1,j-1],f)
                a = 20*((i==3)+(j==3))-k*((i<=2)+(j<=2))
                vals.append(f-2*g[i-1]-2*g[j-1]-a*((x<=3)+(y<=3)))
            w[i-1,j-1] = max(vals)
        assert not w[6].any() and not w[:,6].any()
        s = (np.arange(6)<3).astype(int)
        delta = 1-s[:,None]-s[None,:]
        for mask in masks:
            charge = 9*w[:6,:6]+10*(26-k)
            assert (charge*mask[::-1]).sum() <= 0
            assert ((charge-9*88*delta)*mask[:,::-1]).sum() <= 0
    assert t[6,6] == 0 and 2*t[6].sum() == 760
    print('PASS 3 gate prices and',2*3*len(masks),'monotone sums')
    return np.diff(np.diff(t,axis=0),axis=1)


def shifts(m,n):
    out = []
    if n:
        x = (arb(1000)/(3*n)).sqrt()
        q = tail(x)
    for i in range(1,7):
        row = []
        for j in range(1,m+1):
            u = arb(i*j)/(2*m)
            a = x*(rt*(2*q*u).erfcinv()-x) if n else -u.log()
            row.append(near(S*a))
        out.append(row)
    table = np.array(out,dtype=np.int64)
    assert abs(table).max()<8*S
    return table


def oracle(coeff):
    grid = np.array([near(S*tail(-arb(i)/D))-2 for i in range(-10*D,10*D+1)])
    def lower(x):
        return np.maximum(0,grid[((x//(S//D))+10*D).clip(0,20*D)])

    m = 256
    k = np.arange(280,dtype=np.int64)[:,None]
    tab = shifts(m,0)
    peak = -10**18
    for n in range(30):
        last,tab = tab,shifts(m,n+1)
        low = np.minimum(last,tab)-2
        high = np.maximum(last,tab)+2
        score = 40*m*S
        for i,j in zip(*np.where(coeff)):
            if i>j:
                continue
            a = coeff[i,j]*(1+(i!=j))
            if a>0:
                diff = high[i,:-1]-low[j,-1]
                ss = low[i,:-1]+low[j,-1]
                z = (-2000*k*S-3*np.minimum(n*k*ss,(n+1)*(k+1)*ss))//400000
                z += 100*diff//np.maximum(1,k)+2
                count = m*S-lower(-z).sum(1)
                count[0] = m*S
            else:
                diff = np.maximum(0,low[i]-high[j,-1])
                ss = high[i]+high[j,-1]
                z = (-2000*(k+1)*S-3*np.maximum(n*k*ss,(n+1)*(k+1)*ss))//400000
                z += 100*diff//(k+1)
                count = lower(z).sum(1)
            score = score+a*(i+1)*count
        peak = max(peak,int(score.max()))
    print('oracle 8400 cells, peak',peak,'scale',2*m*S,flush=True)
    assert peak<0


def parts(k,v,w):
    # F_v(w) = A-B. Both pieces decrease in w.
    e = (v*w+v*v/2).exp()
    a,b = tail(w+v-L/v),tail(w+v)
    c = arb(20+k)/10
    return 3*tail(w-L/v)-2*e*a,c*(tail(w)-e*b),c*b-2*a


@cache
def peak(k,m):
    v = arb(m)/200
    l,r = arb(-5),arb(50)
    assert parts(k,v,l)[2]>0 and parts(k,v,r)[2]<0
    for _ in range(30):
        mid = (l+r)/2
        d = parts(k,v,mid)[2]
        if d>0:
            l = mid
        else:
            assert d<0
            r = mid
    return l,r,parts(k,v,l)[0]-parts(k,v,r)[1]


def maximum(k,v,left=None,right=None):
    m = int(200*v)
    if not m:
        return arb(1)
    l,r,top = peak(k,m)
    if left is not None and left>=r:
        w = left
    elif right is not None and right<=l:
        w = right
    else:
        return top
    a,b,_ = parts(k,arb(m)/200,w)
    return a-b


def comparison(k,l,u,a,b,c,d):
    limit = (26-k)*tail(ball(u))/3
    second = maximum(k,l*(2-b),ball(c),ball(d))
    if second+1 < limit:
        return True
    if c>=-l:
        h = 2*F(17,5)**2/(F(17,5)**2+u*u)*(l+c)*(1-b)
        w = ball(c+h/b)
        first = maximum(k,l*a,w)
        if ball(h)>L/ball(l):
            first = first.min(tail(w-L/ball(l*b)))
    else:
        first = maximum(k,l*a)
    return first+second<limit


def gates():
    for start,end,k in ((F(7,5),3,23),(3,4,24),(4,6,25),(6,10,25),
                        (10,14,25),(14,20,25)):
        pending = [tuple(map(F,(start,end,0,1,-5,end+2)))]
        count = 0
        while pending:
            box = pending.pop()
            count += 1
            if comparison(k,*box):
                continue
            l,u,a,b,c,d = box
            widths = (u-l,l*(b-a),(d-c)/2)
            assert max(widths)>F(1,10**7),box
            i = 2*widths.index(max(widths))
            mid = (box[i]+box[i+1])/2
            for j in (i,i+1):
                pending.append(box[:j]+(mid,)+box[j+1:])
        print('PASS gate',start,end,k,count,flush=True)


if __name__ == '__main__':
    constants()
    oracle(tables())
    gates()
