"""Verify the bounds on the log-level derivative of FDR/q for six tests."""
from fractions import Fraction as F
from math import comb
from flint import arb, ctx

assert __debug__
ctx.prec = 96
scale = 10**8
a = F(41,25)
q0,q1 = F(1,20),F(501,10000)
s = arb(2).sqrt()
factor = 1/(2*arb.pi()).sqrt()

def ball(x):
    return arb(x.numerator)/x.denominator

def phi(x):
    return factor*(-x*x/2).exp()

def mills(x):
    return (x/s).erfc()/(2*phi(x))

def quantile(t,q):
    return (1-ball(t*q/3)).erfinv()*s

def upper(x):
    return int((x.upper()*scale).upper().ceil().unique_fmpz())

def weights(j,k):
    return (60//k if 1<j<=k else 0,max(0,60//j-60//k))

def total(p,n):
    return sum(max(p*w,n*v) for k in range(2,7) for j in range(1,7)
               for w,v in [weights(j,k)])/60

def singular():
    r = arb(98)/100
    assert quantile(6,q1)>ball(a)
    assert mills(ball(a))<arb(49)/100
    assert slope<arb(297)/1000 and 1-ball(a)*mills(ball(a))<arb(204)/1000
    b = (arb(49)/100+1/(r*r*ball(a)))*((1-r)/(1+r)).sqrt()
    def top(L):
        d = ((b*b+4*L*L).sqrt()-b)/(2*L)
        return (b+L*d)*phi(d)
    assert top(arb(297)/1000)<arb(102)/1000
    assert slope*phi(arb(1))<arb(73)/1000
    assert top(arb(204)/1000)<arb(81)/1000
    plus,minus = F(102,1000),F(73,1000)
    assert max(total(plus,minus),total(minus,plus))<F(71,100)
    assert total(F(81,1000),F(0))<F(29,100)
    # For true peers of correlation <= -0.98.
    assert 5*phi(5*ball(a))<arb(1)/1000
    print('PASS near singular',flush=True)

def gate_speed(y):
    if abs(y)<=a:
        return ball(y)*slope
    return mills(ball(abs(y)))*(1 if y>0 else -1)

def intervals():
    ts = sorted({F(i,8) for i in range(1,49)} | {F(1,2**k) for k in (4,5,6,7,9,12)})
    assert quantile(ts[0],q0)<arb(47)/10
    for u,v in zip(ts,ts[1:]):
        x,X = quantile(v,q1),quantile(u,q0)
        j = (v.numerator+v.denominator-1)//v.denominator
        assert j-1<=u<v<=j and ((v-u)*4096).denominator==1
        yield x,X,mills(X),mills(x),j,int((v-u)*4096)

def gate_interval(l,r):
    p,n = gate_speed(l),gate_speed(r)
    return ball(l),ball(r),p.min(n),p.max(n)

def column(x,X,m,M,j,length,lo,hi,f,g,R,T,smin,smax):
    # 0 <= R <= rho <= T for gate rows. Negative rho is handled by reflection.
    if T<=0:
        offset = lo-T*x
        gain = g-R*M
        loss = T*m-f
    else:
        offset = (lo-T*X).max(R*x-hi)
        gain = g-R*m
        loss = T*M-f
    d = offset.max(0)/smax
    density = phi(d)/smin
    return length*max(0,upper(density*gain)),length*max(0,upper(density*loss))

def verify():
    raw = list(intervals())
    assert sum(t[-1] for t in raw)==6*4096-1
    take = {k:[weights(t[-2],k) for t in raw] for k in range(2,7)}
    unit = 60*4096*scale
    true_max = 0
    gates = [0,0]
    knots = [F(i,25) for i in range(-175,176)]
    assert -a in knots and a in knots
    spans = [gate_interval(l,r) for l,r in zip(knots,knots[1:])]
    levels = {}
    for k in range(2,7):
        lo,hi = quantile(k,q1),quantile(k,q0)
        levels[k]=lo,hi,mills(hi),mills(lo)
    for i in range(-98,98):
        R,T = arb(i)/100,arb(i+1)/100
        u,v = (1-R*R).sqrt(),(1-T*T).sqrt()
        angles = (R,T,u.min(v),u.max(v))
        value = 0
        for k in range(2,7):
            value += sum(w*column(*row,*levels[k],*angles)[0]
                         for row,(w,_) in zip(raw,take[k]) if w)
        true_max = max(true_max,value)
        if i<0:
            continue
        best = [[0]*5 for _ in range(2)]
        for span in spans:
            dots = [column(*row,*span,*angles) for row in raw]
            for k in range(2,7):
                up,down = 0,0
                for (p,n),(w,v) in zip(dots,take[k]):
                    up += max(p*w,n*v)
                    down += max(n*w,p*v)
                best[0][k-2] = max(best[0][k-2],up)
                best[1][k-2] = max(best[1][k-2],down)
        for sign in (0,1):
            gates[sign] = max(gates[sign],sum(best[sign]))
    # t<1/4096 uses 2.1. Outside [-7,7] use 0.00001 on all t>=1/4096.
    assert factor/((1-(arb(98)/100)**2).sqrt())<arb(21)/10
    assert (arb(21)/10)*(-(49-(arb(47)/10)**2)/2).exp()<arb(1)/100000
    tail = sum(F(21,10*4096)*(1-F(1,k)) for k in range(2,7))
    # Add a uniform contribution for the outer y cells.
    outside = total(F(1,100000),F(1,100000))
    print('truth',F(true_max,unit),'gate',*[F(v,unit)+tail for v in gates],
          'outer contribution',outside,flush=True)
    assert F(true_max,unit) < F(29,100)
    assert F(max(gates),unit)+tail+outside < F(71,100)
    print('PASS regular angles')

def extension():
    # Equicorrelated null constants proved in proof.md and checked by levels.py.
    def density(k):
        return F(11,20) if k==2 else F(3,4)**comb(k,2)
    miss = sum(comb(5,k-1)*(k*q0/6)**(k-1)*density(k) for k in range(2,7))
    assert miss < F(1,20) and q1 < 2*q0
    for n,U,steps in [(5,F(28853,576000),33),(4,F(50089916,10**9),35),
                      (4,F(180509,3600000),2)]:
        D = F(n,6)*((n-1)*F(29,100)+(6-n)*F(71,100))
        difference = U/q0 + (q1/q0)*D-F(19,20)
        margin = F(5014534,10**8)-U-F(steps,10**6)*difference
        assert margin>0
        print('PASS implication',n,'given',U,'slope',D,'right endpoint',
              q0+F(steps,10**6),'margin',margin)

slope = mills(ball(a))/ball(a)
if __name__=='__main__':
    singular()
    verify()
    extension()
