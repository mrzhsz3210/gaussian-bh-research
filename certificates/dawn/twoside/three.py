"""One uniform certificate for three two-sided Gaussian tests, 0 < q <= 0.10."""
from functools import reduce
from flint import arb as R, ctx

assert __debug__
ctx.prec = 112
norm = 1/(2*R.pi()).sqrt()
root = R(2).sqrt()
z = {l:(1-R(l)/30).erfinv()*root for l in (1,2,3)}
cut = R(3)/5
d0 = R(2)/25
r0 = 1-d0**2/2

def tail(x):
    return (x/root).erfc()/2

def phi(x):
    return norm*(-x*x/2).exp()

def outside(m):
    return tail(z[3]-m)+tail(z[3]+m) if m<z[3] else R(1)

def weight(v,b):
    return R(b-1).min(b/(60*tail(v))-1).max(0)

def mesh():
    grid = [z[3],z[2],z[1],R(3),R(4),R(6)]
    for j,(a,b) in enumerate(zip(grid,grid[1:])):
        assert b>a
        for k in range(32):
            x,y = a+(b-a)*k/32,a+(b-a)*(k+1)/32
            yield j,x,y,60*(tail(x)-tail(y)),weight(x,2),weight(y,2),weight(y,3)

def weak(cells):
    c = R(9)/100
    s = (1-c*c).sqrt()
    fac = 4*phi(R(1))/(s*(1-c)**2*(1-2*c*c/(1-c)))
    P = R(0)
    B = 60*fac*(z[2]*phi(z[2])+4*z[3]*phi(z[3]))/z[3]**2
    for j,x,y,dm,lo,hi,w3 in cells:
        if j>=1:
            P += dm*lo*2/(1+c)*(-(c*(y-z[2])/s)**2/2).exp()*(1-outside(c*(y+z[2])/(1-c)))
    print('weak',P.str(9),B.str(9),(P-c*B).str(9))
    assert P-c*B>R('0.24')

def edge(cells,U,l,r):
    s,t = (1-r*r).sqrt(),(1-l*l).sqrt()
    b = -180*tail(R(6))
    for j,x,y,dm,lo,hi,w3 in cells:
        out = outside(U*(y+z[3])/(1-r)) if 2*U<1-r else R(1)
        b -= dm*w3*out*(-l*x*z[3]/(1-l)).exp()
        if j>=1:
            mb = U*((y+z[2])/(1+l)).max((y-z[2])/(1-r))
            retain = 1-outside(mb) if 2*U<1+l else R(0)
            diff = retain*(l*x*z[2]/(1+l)).exp()-(-l*x*z[2]/(1-l)).exp()
            f = z[2]/y*(-(r*(y-z[2])/s)**2/2).exp()
            v = diff.min(diff*f)
            b += dm*(lo*v).min(hi*v)
    return (b*l/t).min(b*r/s)

def middle(cells):
    cuts = [90,100,120,160,200,240,280,320,360,400,440,480,520,560,580,600]
    for a,b in zip(cuts,cuts[1:]):
        assert a<b and a%5==b%5==0
        e = [edge(cells,R(b)/1000,R(i)/1000,R(i+5)/1000) for i in range(0,b,5)]
        L = reduce(R.min,e)
        U = reduce(R.min,e[a//5:])
        print('middle',a,b,(U+2*L).str(10))
        assert U+2*L>R('0.01')

def entry(a,b,grid,negative=False):
    sa,sb = (1-a*a).sqrt(),(1-b*b).sqrt()
    stop = (1-b)*z[3]/sb
    ans = R(0)
    for u,v,mass in grid:
        if not v<stop or (negative and v>0):
            break
        p = [60*tail((z[l]-sb*v)/b) for l in (2,3)]
        t = [60*tail((z[l]-sa*u)/a) for l in (2,3)]
        ans += mass*reduce(R.min,[1-p[0]/2,(1-p[1]/3)/2,t[0]/3,t[1]/6])
    return ans

def strong():
    y = z[3]
    fac = (2*R(2).log()+3*R(3).log())/60
    h = cut/(1-cut)
    assert h*y*y>1
    small = fac/(R(1).exp()*y*y)
    big = fac*h*(-h*y*y).exp()
    assert 2*small+big<R('0.0233')
    delta = (1-r0)*y*y
    assert y*tail(y)/phi(y)>R('.79')
    assert 1-2*cut*R('.79')/(1+cut)<R('.41')
    assert (delta+4*(2*delta).sqrt())/r0<R('.55')
    assert R('.55')*(1+2*(1-r0)/r0)<y*y
    assert (1+2*(1-r0)/r0)/y**2<R('.38')
    grid = []
    for i in range(-800,400):
        u,v = R(i)/200,R(i+1)/200
        grid.append((u,v,tail(u)-tail(v)))
    low = R(1)
    todo = [(cut,r0)]
    count = 0
    while todo:
        a,b = todo.pop()
        value = entry(a,b,grid)
        count += 1
        if value>R('0.024'):
            low = low.min(value)
        else:
            assert b-a>R('1e-8')
            mid = (a+b)/2
            todo.extend([(a,mid),(mid,b)])
    end = entry(r0,r0,grid,True)
    assert end>R('0.024')
    print('strong',count,low.str(10),end.str(10),'debit', (2*small+big).str(10))

def contract():
    assert 2*r0*r0-1>cut and z[3]>2*d0
    s = (1-d0*d0/4).sqrt()
    a = cut/s
    for c in (2,3):
        loss = R(0)
        for j in (1,2):
            ratio = phi(z[j])/phi(z[c])
            v = (z[j]-z[j+1])/d0
            b = z[j]*d0/2
            loss += ratio/s*(b*b/2).exp()*(phi(v-b)-(v-b)*tail(v-b))
        gain = R(0)
        for i in range(200):
            u,w = R(i)/100,R(i+1)/100
            x = (z[c]+d0*w/2)/s
            safe = R(1)
            if c<3:
                t = (z[3]-a*x)/(1-a*a).sqrt()
                if not(t>w and z[3]>w):
                    continue
                safe -= tail((t*t-w*w).sqrt())+tail(z[3]-w)
                if not safe>0:
                    continue
            gain += (phi(u)-phi(w))*phi(x)/phi(z[c])*safe/(c-1)
        print('contract',c,gain.str(10),(2*loss).str(10))
        assert gain>2*loss+R('0.03')

if __name__=='__main__':
    cells = list(mesh())
    weak(cells)
    middle(cells)
    strong()
    contract()
    print('PASS three, all 0<q<=0.10')

