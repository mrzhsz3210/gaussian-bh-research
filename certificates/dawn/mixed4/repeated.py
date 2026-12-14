"""Two-sided all-null Simes comparison for multiplicities 2,1,1 at q=0.05."""
from flint import arb, ctx

assert __debug__
ctx.prec = 96
root = arb(2).sqrt()
norm = 1/(2*arb.pi()).sqrt()
zero, one = arb(0),arb(1)


def phi(x):
    return norm*(-x*x/2).exp()


def tail(x):
    return (x/root).erfc()/2


z = {i: (1-arb(i)/80).erfinv()*root for i in range(1,5)}
stop = arb(6)
pairs = ((1,2),(1,3),(2,3))


def mesh(n):
    # Split at every kink of the weights.
    grid = [z[4],z[3],z[2],z[1],arb(3),arb(4),stop]
    def weights(x):
        p = 160*tail(x)
        return {(a,b): ((1-arb(a)/b)*p).min(a*(1-p/b)).max(0)
                for a,b in pairs+((1,4),(2,4))}
    for j,(l,r) in enumerate(zip(grid,grid[1:])):
        for k in range(n):
            x,y = l+(r-l)*k/n, l+(r-l)*(k+1)/n
            assert x<y
            u,v = weights(x),weights(y)
            yield j,x,y,{t:(u[t].min(v[t]),u[t].max(v[t])) for t in u}


def outside(m):
    if not m<z[4]:
        return one
    return (tail(z[4]-m)+tail(z[4]+m)).min(1)


def small(cells):
    c = one/20
    s = (1-c*c).sqrt()
    factor = 4*phi(one)/(s*(1-c)**2*(1-2*c*c/(1-c)))
    for a,b in pairs:
        P = zero
        N = 160*tail(stop)*(z[b]*phi(z[b])+2*z[4]*phi(z[4]))
        for j,x,y,w in cells:
            if j>=4-b:
                mass = (1-outside(c*(y+z[b])/(1-c)))
                P += (y-x)*w[a,b][0]*2*x*z[b]*phi((z[b]+c*y)/s)*mass
            N += (y-x)*y*(w[a,b][1]*z[b]*phi(z[b])+2*w[a,4][1]*z[4]*phi(z[4]))
        N *= factor
        print('small',a,b,'P',P.str(9),'N',N.str(9),flush=True)
        assert P>one/20 and N<one/2


def edge(cells,R,l,r):
    # All |correlations| <= R, and the current edge belongs to [l,r].
    smin,smax = (1-r*r).sqrt(),(1-l*l).sqrt()
    neg_tail = 160*tail(stop)/stop
    bounds = {ab:-neg_tail*(phi(z[ab[1]])+phi(z[4])) for ab in pairs}
    for j,x,y,w in cells:
        out = outside(R*(y+z[4])/(1-r))
        fourth = phi((z[4]+l*x)/smax)*out
        first = {}
        for b in (2,3):
            if j<4-b:
                first[b] = zero
                continue
            m = R*((y+z[b])/(1+l)).max((y-z[b])/(1-r))
            offset = abs(z[b]-l*x).max(abs(z[b]-r*y))
            first[b] = phi(offset/smin)*(1-outside(m))-phi((z[b]+l*x)/smax)
        for a,b in pairs:
            lo,hi = w[a,b]
            net = (lo*first[b]).min(hi*first[b])-w[a,4][1]*fourth
            bounds[a,b] += (y-x)*net
    total = (bounds[1,2]*2).min(bounds[1,3]+bounds[2,3])
    return (total*l/smax).min(total*r/smin)


def regular(cells):
    # Integer units of 1/1000. Each interval reaches all edges up to its right end.
    bands = [(50,80,2),(80,140,5),(140,220,10),(220,320,10),
             (320,420,10),(420,500,10),(500,560,10),(560,625,10)]
    prev = 50
    for a,b,step in bands:
        assert a==prev and a<b
        prev = b
        lows,highs = [],[]
        for l in range(0,b,step):
            r = min(l+step,b)
            value = edge(cells,arb(b)/1000,arb(l)/1000,arb(r)/1000)
            lows.append(value)
            if r>a:
                highs.append(value)
        lo,hi = min(lows),min(highs)
        assert all(val>=lo for val in lows if val is not lo)
        assert all(val>=hi for val in highs if val is not hi)
        print(a,b,'counts',len(lows),'all',lo.str(10),'largest',hi.str(10),
              'net',(hi+2*lo).str(10),flush=True)
        assert hi+2*lo>0
    assert prev==625


if __name__=='__main__':
    cells = list(mesh(16))
    small(cells)
    regular(cells)
    print('PASS 2+1+1 absolute correlations <= 5/8')
