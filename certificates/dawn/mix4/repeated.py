"""One set of bounds for every 0<q<=1/20, all nulls with weights 2,1,1."""
from flint import arb,ctx

assert __debug__
ctx.prec = 96
zero,one = arb(0),arb(1)
root = arb(2).sqrt()
norm = 1/(2*arb.pi()).sqrt()
z = {b: (1-arb(b)/80).erfinv()*root for b in range(1,5)}
pairs = [(1,2),(1,3),(2,3)]
stop = arb(6)


def phi(x):
    return norm*(-x*x/2).exp()


def tail(x):
    return (x/root).erfc()/2


def outside(m):
    if not m<z[4]:
        return one
    return tail(z[4]-m)+tail(z[4]+m)


def mesh(n):
    grid = [z[4],z[3],z[2],z[1],arb(3),arb(4),stop]
    def weight(x):
        p = 160*tail(x)
        return {(a,b):(b-a+zero).min(a*(b/p-1)).max(0)
                for a,b in pairs+[(1,4),(2,4)]}
    for j,(l,r) in enumerate(zip(grid,grid[1:])):
        for k in range(n):
            x,y = l+(r-l)*k/n,l+(r-l)*(k+1)/n
            mass = 160*(tail(x)-tail(y))
            assert mass>0
            yield j,x,y,mass,weight(x),weight(y)


def small(cells):
    c = one/20
    s = (1-c*c).sqrt()
    F = 4*phi(one)/(s*(1-c)**2*(1-2*c*c/(1-c)))
    for a,b in pairs:
        P = zero
        N = 160*F*((b-a)*z[b]*phi(z[b])+2*(4-a)*z[4]*phi(z[4]))/z[4]**2
        for j,x,y,mass,lo,hi in cells:
            if j<4-b:
                continue
            keep = 1-outside(c*(y+z[b])/(1-c))
            P += mass*lo[a,b]*2/(1+c)*(-(c*(y-z[b])/s)**2/2).exp()*keep
        print('small',a,b,P.str(9),N.str(9))
        assert P>arb('2.2') and N<40


def edge(cells,U,l,r):
    smin,smax = (1-r*r).sqrt(),(1-l*l).sqrt()
    bounds = {(a,b):-160*tail(stop)*(b-a+4-a) for a,b in pairs}
    for j,x,y,mass,lo,hi in cells:
        m4 = U*(y+z[4])/(1-r)
        out = outside(m4) if 2*U<1-r else one
        fourth = out*(-l*x*z[4]/(1-l)).exp()
        val = {}
        for b in (2,3):
            if j<4-b:
                val[b] = zero
                continue
            mb = U*((y+z[b])/(1+l)).max((y-z[b])/(1-r))
            retain = 1-outside(mb) if 2*U<1+l else zero
            diff = retain*(l*x*z[b]/(1+l)).exp()-(-l*x*z[b]/(1-l)).exp()
            f = z[b]/y*(-(r*(y-z[b])/smin)**2/2).exp()
            val[b] = diff.min(diff*f)
        for a,b in pairs:
            term = (lo[a,b]*val[b]).min(hi[a,b]*val[b])-hi[a,4]*fourth
            bounds[a,b] += mass*term
    u = (2*bounds[1,2]).min(bounds[1,3]+bounds[2,3])
    return (u*l/smax).min(u*r/smin)


def regular(cells):
    bands = [(50,80,2),(80,140,5),(140,220,10),(220,320,10),
             (320,420,10),(420,500,10),(500,560,10),(560,625,10)]
    prev = 50
    for a,b,step in bands:
        assert a==prev and a<b
        prev = b
        lows = highs = arb(1000)
        for l in range(0,b,step):
            r = min(l+step,b)
            value = edge(cells,arb(b)/1000,arb(l)/1000,arb(r)/1000)
            lows = lows.min(value)
            if r>a:
                highs = highs.min(value)
        print(a,b,'min',lows.str(8),'maxedge',highs.str(8),'sum',(highs+2*lows).str(8),flush=True)
        assert highs+2*lows>0
    assert prev==625


if __name__=='__main__':
    cells=list(mesh(16))
    small(cells)
    regular(cells)
    print('PASS 2+1+1 all 0<q<=0.05')
