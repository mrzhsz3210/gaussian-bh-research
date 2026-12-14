"""Radial path prices for one-sided Gaussian BH, K=6."""
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
import json
from pathlib import Path
import sys

from flint import arb, ctx

assert __debug__
ctx.prec = 112
root = arb(2).sqrt()
norm = 1/(2*arb.pi()).sqrt()
G = 10**6
S = 60*G
D = 1000*S
H = 4
M = 40
q0 = F(1,20)
cases = [(5,1,820),(4,1,710),(5,-1,560)]


def ball(x):
    return arb(x.numerator)/x.denominator


def phi(x):
    return norm*(-x*x/2).exp()


def z(t,q):
    return (1-ball(t*q/3)).erfinv()*root


def labels(n,sign):
    lo,hi = (q0,F(503,10000)) if sign>0 else (F(497,10000),q0)
    assert 2*(ball(hi/lo)).log() < arb(13)/1000
    def speed(k,q):
        x = z(k,q)
        return k*ball(q)/(6*x*phi(x))
    def outward(k):
        a,b = speed(k,lo),speed(k,hi)
        lower,upper = int((G*a).floor().unique_fmpz()),int((G*b).ceil().unique_fmpz())
        assert 0<lower<a*G and a<b and b*G<upper
        return lower,upper
    true = [outward(k) for k in range(1,7)]
    if sign>0:
        fav = [true[0]]*6
        adv = true
    else:
        fav = true
        adv = [(190000,190000)]*6
    table = {}
    states = 0
    for h in range(7-n):
        speed_rows = [true]*n+[fav]*(6-n-h)+[adv]*h
        step = (1,)*(6-h)+(-1,)*h
        order = []
        for truth in combinations_with_replacement(range(1,8),n):
            for tail in product(range(1,8),repeat=6-n):
                vals = truth+tail
                order.append((-sum(x*r for x,r in zip(vals,step)),vals))
        prev = {}
        for _,x in sorted(order):
            states += 1
            truth = x[:n]
            r = max([0]+[k for k,j in enumerate(sorted(x),1) if j<=k])
            f = sum(j<=r for j in truth)*(60//max(1,r))
            best = 0 if truth[0]==7 or sign>0 else None
            for i,delta in enumerate(step):
                v = x[i]+delta
                if not 1<=v<=7:
                    continue
                y = x[:i]+(v,)+x[i+1:]
                if i<n:
                    y = tuple(sorted(y[:n]))+y[n:]
                p,g = prev[y]
                change = sign*(f-g)
                gamma = speed_rows[i][min(x[i],v)-1][change>0]
                cost = p+gamma*change
                if best is None or cost>best:
                    best = cost
            assert best is not None
            assert truth[0]<7 or (f==0 and best==0)
            assert best<=S*sum(j<=6 for j in truth)
            prev[x] = best,f
            table.setdefault(truth,set()).add((best,f))
    print('labels',n,sign,states,len(table),flush=True)
    return table


def prices_at(tab,sign,c,i):
    for x,poss in tab.items():
        yield max((1000//H)*i*p-sign*c*G*f for p,f in poss)


def audit(tab,n,sign,c,rows):
    assert len(rows)==(M+n)*H+1
    coeff = [tuple(x.count(j) for j in range(1,7)) for x in tab]
    for i,row in enumerate(rows,-n*H):
        assert len(row)==6 and all(type(u) is int for u in row)
        for b,rhs in zip(coeff,prices_at(tab,sign,c,i),strict=True):
            assert sum(x*y for x,y in zip(b,row))>=rhs


def positive(m,y):
    if y<0:
        return m-y
    assert y>0
    if m==4:
        u = y/2
        return (4+y)*(-u).exp()
    assert m==3
    v = y.sqrt()
    return (3-y)*(v/root).erfc()+6*v*phi(v)


def expected(rows,n,sign,k,N=768):
    w = [r[k-1] for r in rows]
    # The radial argument at q differs from its value at q0 by at most 0.013.
    # Pay for either of the two slopes the segment of length 0.013 may meet.
    charge = [0]*len(w)
    raw = [H*(v-u) for u,v in zip(w,w[1:])]+[D]
    for i,t in enumerate(raw[:-1]):
        adj = raw[i-sign] if i-sign>=0 else 0
        amount = (13*max(0,-sign*t,-sign*adj)+999)//1000
        charge[i] = max(charge[i],amount)
        charge[i+1] = max(charge[i+1],amount)
    charge[-1] = max(charge[-1],(13*max(0,-sign*D,-sign*raw[-2])+999)//1000)
    w = [u+v for u,v in zip(w,charge)]
    slopes = [H*(v-u) for u,v in zip(w,w[1:])]+[D]
    plus,minus = max(0,max(slopes)),max(0,-min(slopes))
    diffs = [(arb(i)/H-n,y-x) for i,(x,y) in enumerate(zip(slopes,slopes[1:]),1) if x!=y]
    total = arb(0)
    a = arb(k-1)
    for i in range(1,N+1):
        end = F(i*i,N*N) if k==1 else F(k-1)+F(i,N)
        b = ball(end)
        mid = (a+b)/2
        sq = ((1-mid/60).erfinv()*root)**2
        value = w[0]+slopes[0]*(sq+n-1)
        for y,delta in diffs:
            value += delta*positive(n-1,y+n-sq)
        left = mid if i==k==1 else mid-a-a*(mid/a).log()
        right = b*(b/mid).log()-b+mid
        total += value*(b-a)+2*(plus*left+minus*right)
        a = b
    return total/D


def check():
    sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'audit'))
    from slope import slopes
    for i in range(-12,12):
        lo,hi = slopes(F(2000+i,40000),F(2001+i,40000))
        if i<0:
            assert hi<ball(F(100667,100000))
        else:
            assert lo>ball(F(10065,10000))
    print('PASS 24 equicorrelation intervals')
    ctx.prec = 112
    data = json.loads(Path('radial_prices.json').read_text(encoding='utf-8-sig'))
    for n,sign,c in cases:
        rows = data[str((n,sign,c))]
        tab = labels(n,sign)
        audit(tab,n,sign,c,rows)
        amounts = [expected(rows,n,sign,k) for k in range(1,7)]
        cost = n*sum(amounts)/6
        print('prices',*(v.str(8) for v in amounts),'cost',cost.str(10),flush=True)
        U = F(47989,960000) if n==5 else F(180223,3600000)
        B = F(5014534,10**8)
        step = F({(5,1):284,(4,1):117,(5,-1):206}[n,sign],10**6)
        ref = F(10065,10000) if sign>0 else F(100667,100000)
        p = F(c,1000)
        assert 0<p<1 and B>U and cost>0 and 0<step<=F(3,10000)
        delta = ball(sign*(p*U/q0-ref))+cost*ball(1+sign*p*step/(2*q0))
        margin = ball(B-U)-delta*ball(step)
        assert margin>0 and delta>0
        assert ball(sign*(p*U/q0-ref))+cost*ball(1-p*step/q0)>0
        print('PASS',n,sign,'endpoint',q0+sign*step,'margin',margin.str(9),flush=True)


if __name__=='__main__':
    check()

