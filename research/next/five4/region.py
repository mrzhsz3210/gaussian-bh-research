"""Bound the Plackett derivative of a symmetric three-bin price."""
from itertools import combinations_with_replacement, permutations
from functools import lru_cache
from flint import arb,ctx,fmpq
from obstruction import z
from uniform import coeff
ctx.prec=85
Z=z[1:]


cost={t:fmpq(w,60*len(set(permutations(t)))) for t,w in zip(combinations_with_replacement(range(6),3),coeff)}
def C(i,j,k):return cost[tuple(sorted((i,j,k)))]
def second(i,j,k):return C(i,j,k)+C(i+1,j+1,k)-C(i+1,j,k)-C(i,j+1,k)
data=[]
for i in range(5):
    for j in range(5):
        d=[second(i,j,k) for k in range(6)]
        data.append((Z[i]+Z[j],Z[i]-Z[j],d[-1],[(t,a-b) for t,a,b in zip(Z,d,d[1:]) if a!=b]))

@lru_cache(None)
def density(l,u):
    r=interval(l,u)
    assert r.contains(arb(l)/100000) and r.contains(arb(u)/100000)
    return r,[(-(x*x/(1+r)+y*y/(1-r))/4).exp() for x,y,_,_ in data]

def interval(l,u):
    v=arb(l+u,u-l)/200000
    assert v.contains(arb(l)/100000) and v.contains(arb(u)/100000)
    return v

def check(r,s,t):
    x,w=density(*r)
    y,z1=interval(*s),interval(*t)
    a=(y+z1)/(2*(1+x))
    b=(y-z1)/(2*(1-x))
    v=1-a*(y+z1)-b*(y-z1)
    assert v>0
    sigma=(2*v).sqrt()
    out=arb(0)
    for f,(u,h,base,terms) in zip(w,data):
        m=a*u+b*h
        out+=f*(base+sum(d*(1+((p-m)/sigma).erf())/2 for p,d in terms))
    return out/(2*arb.pi()*(1-x*x).sqrt())


def split(box):
    lo,hi=box
    m=(lo+hi)//2
    return [(lo,m),(m,hi)]

def certify(r,s,t):
    a=check(r,s,t)
    if a < -arb(2)/1000:
        return 1
    if min(u-l for l,u in (r,s,t))<=1:
        raise ArithmeticError((r,s,t,a))
    return 1+sum(certify(i,j,k) for i in split(r) for j in split(s) for k in split(t))

def chunk(r):
    nodes=[(j,j+200) for j in range(59900,71000,200)]
    return sum(certify(r,s,t) for j,s in enumerate(nodes) for t in nodes[j:])

def switches():
    phi=lambda x:(-x*x/2).exp()/(2*arb.pi()).sqrt()
    D=100*(2*phi(Z[0])-phi(Z[1]))
    def g(x):
        return (D*x/(2*(2*(1-x*x)).sqrt())).erf()
    peak=arb(0)
    for k in range(600,711):
        r=arb(k)/1000
        start=next(m for m in range(890,940) if arb(m*m)/10**6>=(1+r)/2)
        top=4*g(arb(start)/1000)
        for m in range(start,1000):
            x=arb(m)/1000
            y=r*x+((1-r*r)*(1-x*x)).sqrt()
            top=top.max((1 if m==999 else g(arb(m+1)/1000))+3*g(y))
        peak=peak.max(top-3*arb(k-600)/1000)
    print('adjusted switch sum',peak.str(12))
    assert peak < arb('1.58')

if __name__=='__main__':
    from concurrent.futures import ProcessPoolExecutor
    assert __debug__
    tiny=(59900,60000)
    d=check(tiny,tiny,tiny)
    assert d > -arb(1)/100
    print('baseline derivative',d.lower().str(12),flush=True)
    switches()
    with ProcessPoolExecutor(max_workers=3) as pool:
        n=sum(pool.map(chunk,[(i,i+200) for i in range(59900,71000,200)]))
    print('PASS',n,'boxes, partial derivative <= -0.002')
