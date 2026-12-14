"""Two assigned alternatives with two true directions, both of size two."""
from fractions import Fraction as F
from flint import arb
from one import cdf,require,N
from two import chords,integrate,ball


def density(z):
    return (-z*z/2).exp()/(2*arb.pi()).sqrt()


def near_far():
    eta=arb(0)
    for h in [arb(2)/3,arb(1)/2]:
        b=h-arb(1)/6
        eta+=((2-b)*((2-b)/(2-h)).log()-b*(h/b).log())*density(arb(0))
    require(eta<arb('.030'),eta)
    step=100
    n=3*step
    m=256
    widths=[]
    for i in range(1,m):
        y=arb(i)/m
        widths.append(sum((((2-y)*k/(2*y)).log()).max(0) for k in (1,2)))
    f=[arb(1)]
    for i in range(1,n+1):
        f.append((1+sum(2*cdf(z*step/(2*i))-1 for z in widths))/m)
    def cap(i,j):
        k=max(i,j)
        v=arb(7)/6 if k==0 else (1+arb(3)/k).min(arb(7)/6)
        return (f[i]+f[j]).min(v)
    maxnear=n
    for i in range(n+1):
        for j in range(i,n+1):
            if cap(i,j)+cap(max(0,n-1-i),max(0,n-1-j))<2:
                continue
            maxnear=min(maxnear,j)
            require(i<60 and j>=240,(i,j))
    print('far lower grid index',maxnear)


def cut_bounds():
    s=arb(3)/5
    t=arb(12)/5
    require(arb(2)/3+2*(arb(4)/3).log()*density(arb(0))/t+cdf((arb(4)/6).log()/s+s/2)/2<arb('.9875'),'rank 4')
    z=arb(25).log()/t
    require(arb(1)/2+2*(cdf(z-t/2)+25*cdf(-z-t/2))/3<arb('.9875'),'rank 3')
    require(cdf(arb(6).log()/t-t/2)<cdf(arb('-.4')),'small')
    b=arb(20).log()-s*s/2
    require(density(b/s)/b<arb('.001'),'rare')
    require(1/(arb(3)/2).log()<arb('2.5') and 1/arb(2).log()>arb('1.4'),'slopes')


def line_integral(l,h,s,c):
    # Integral of s*z+c against the standard Gaussian. None denotes an infinite endpoint.
    p=arb(0) if l is None else cdf(ball(l))
    q=arb(1) if h is None else cdf(ball(h))
    x=arb(0) if l is None else density(ball(l))
    y=arb(0) if h is None else density(ball(h))
    return ball(s)*(x-y)+ball(c)*(q-p)


def check_weighted():
    grid=[F(i,100) for i in (57,92,124,165)]
    for i,z in enumerate(reversed(grid),1):
        r=arb(i)/8
        p=((2+3*r/2)/(2-3*r)).log()*density(arb(0))*5/12
        require(p<cdf(-ball(z)),(z,p))
    pos=arb(5)/12*line_integral(2,None,1,-2)
    neg=arb(5)/6*line_integral(F(-2,5),0,0,1)
    require(pos-neg<arb('-.01'),'left')
    pos=arb(5)/12*line_integral(grid[2],None,F(1,2),1)
    neg=arb(1)/3*line_integral(-1,F(1,2),0,1)
    require(pos-neg<arb('-.01'),'right')
    peak=arb(-1)
    for j in range(-20,20):
        w,u=F(j,10),F(j+1,10)
        cuts=sorted(set(grid+[-w,-u,F(5,6)-w,F(-2,5),-u-F(25,21)]))
        val=arb(0)
        for l,h in zip(cuts,cuts[1:]+[None]):
            z=l+1 if h is None else (l+h)/2
            k=F(-1,3)+F(sum(z>=x for x in grid),8)
            s=c=F(0)
            if k<0 and z>-w:
                if z+w>F(5,6):c+=k*F(5,3)
                else:s+=2*k;c+=2*k*w
            if k>0 and z>-u:
                s+=F(5,2)*k;c+=F(5,2)*k*u
            if z>=F(-2,5) and z<-u:
                if -z-u>F(25,21):c-=F(5,6)
                else:s+=F(7,10);c+=F(7,10)*u
            val+=line_integral(l,h,s,c)
        require(val<arb('-.01'),(w,val))
        peak=peak.max(val)
    print('weighted upper bound',peak.str(12))


if __name__=='__main__':
    H=chords(2,2,2,0)
    for k in range(3*N):
        require(integrate(H,k)<2,k)
    u,v,w=chords(2,2,2,0,'diff')
    require(u==v==0 and all(c<0 for x,c in w.items() if x!=1),w)
    J=sum(ball(c)*ball(x).sqrt()*(-ball(x).log()**2/18).exp() for x,c in w.items())
    require(J<0,J)
    near_far()
    cut_bounds()
    check_weighted()
    print('PASS, two groups of size two')
