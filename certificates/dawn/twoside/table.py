"""Arb integral bounds for the four two-sided Gaussian tests at q=1/20."""
from flint import arb as A, ctx

ctx.prec = 96
c = 1/(2*A.pi()).sqrt()
h = A(1)/80
sqrt2 = A(2).sqrt()
z = [None]+[(i*h).erfcinv()*sqrt2 for i in range(1,5)]
D = 800
P = 10**12
cuts = [195,208,224,238,250,260,270,280,290,300,310,320,330,340,355,370,400,450,520,600]

def phi(x): return c*(-x*x/2).exp()
def tail(x): return (x/sqrt2).erfc()/2
def lo(x): return int((x*P).lower().floor().unique_fmpz())
def hi(x): return int((x*P).upper().ceil().unique_fmpz())
def prim(x): return (x*tail(x)-phi(x))*160

def weights(x,y):
    # Integrate w_l over [x,y] without any threshold in the interior.
    m = (x+y)/2
    t = prim(y)-prim(x)
    return [A(0) if m<z[l] else
            (y-x-t/l if m<z[l-1] else t/(l*(l-1))) for l in range(2,5)]

def slabs():
    for a,b in zip(cuts,cuts[1:]):
        xs = [A(i)/200 for i in range(2*a,2*b+1)]
        xs.extend(t for t in z[1:] if xs[0]<t and t<A(b)/100)
        xs.sort()
        slab = []
        for x,y in zip(xs,xs[1:]):
            w,j,k = weights(x,y)
            if y<=z[4] or (x+y)/2<z[4]: continue
            assert w>=0 and j>=0 and k>=0
            slab.append((x,y,w,w+j,w+j+k))
        yield slab

def row(slabs,r,t,uniform):
    s,u = (1-r*r).sqrt(),(1-t*t).sqrt()
    mult = t/u
    wider = uniform and r<A(1)/10
    mills = [None,None]+[tail(a)/phi(a) for a in z[2:]]
    blocks = []
    for slab in slabs:
        net = pos = m2 = m3 = m4 = A(0)
        for x,y,w,v,u4 in slab:
            if wider: hazard = phi(y)/tail(y)
            if w>0:
                low = z[2]-t*y
                high = z[2]-r*x
                d = abs(low).max(abs(high))
                pos += mult*phi(A(0).max(low).max(-high)/s)*w
                net += r/s*phi(d/u)*(1-(-2*r*x*z[2]/(1-r*r)).exp())*w
                neg = mult*phi((z[2]+r*x)/s)*w
                m2 += neg
                if wider: net -= neg*(mills[2]*hazard-1)
            if v>0: m3 += mult*phi((z[3]+r*x)/s)*v*(mills[3]*hazard if wider else 1)
            m4 += mult*phi((z[4]+r*x)/s)*u4*(mills[4]*hazard if wider else 1)
        blocks.append((lo(net),hi(pos),hi(m2),hi(m3),hi(m4)))
    return blocks

def run(uniform=False):
    slab = list(slabs())
    print('mesh',D,'quadrature cells',sum(map(len,slab)),flush=True)
    # The tail after 6 is smaller than 10^-8 for any sum of negative terms.
    assert -prim(A(6)) < A('1e-7')
    # For every l, (r/s) phi((z_l+rx)/s) <= phi(z_l)/(e z_l x).
    assert sum(phi(v)/(A(1).exp()*v*6) for v in z[2:]) < A('.01')
    rows = [row(slab,A(i)/D,A(i+1)/D,uniform) for i in range(5*D//8)]
    if uniform:
        assert z[4]*tail(z[4])/phi(z[4]) > A('.83')
        assert h/2*9*160*tail(A(6)) < A('1e-8')
        return rows
    neg = [sum(a+b+c for _,_,a,b,c in rr)+10000 for rr in rows]
    print('negative, scaled by', P, max(neg), 'last cell', neg[-1],flush=True)
    assert max(neg)<325*P//100000 and neg[-1]<2*P//100000
    return rows

if __name__=='__main__':
    assert __debug__
    run()
