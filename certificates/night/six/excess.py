"""One alternative controls the excess of a singleton over 2/3."""
from verify import Q,scale
from tables import arb,D,upper,normal,require

def maxima(t):
    """Certified upper bounds on sup_u E f and sup_u E g, respectively."""
    s=arb(t.numerator)/t.denominator
    if s==0:return arb(1)/6,arb(1)/6
    h=(arb(4)/3).log()
    b=arb(2).log()
    c=arb(3).log()
    def sign_f(u):
        a=-u/s-s/2
        return 2*normal(a)-normal(a+h/s)
    def sign_g(u):
        a=-u/s-s/2
        if a>0:return normal(-a)-3*normal(-a-b/s)+2*normal(-a-c/s)
        return -normal(a)+3*normal(a+b/s)-2*normal(a+c/s)
    def locate(sign):
        l,r=arb(-100),arb(100)
        require(sign(l)>0 and sign(r)<0)
        for _ in range(46):
            m=(l+r)/2
            z=sign(m)
            if z>0:l=m
            elif z<0:r=m
            else:raise ArithmeticError("uncertain derivative")
        return l,r
    l,r=locate(sign_f)
    F=D(s,r)-2*D(s,l-h)/3-arb(1)/3
    l,r=locate(sign_g)
    G=D(s,r-b)-D(s,l)/6-D(s,l-c)
    return F,G

def excess(k):
    """Returns an upper bound on gain minus 2/3 in millionths for s >= k/20."""
    return min(166667,upper(sum(maxima(Q(k,20)))))

if __name__=="__main__":
    for k in range(121):
        f,g=maxima(Q(k,20))
        e=min(166667,upper(f+g))
        if k%5==0:print(k,"/20",f.str(9),g.str(9),e)
        require(0<=e<=166667)
    print('PASS 121 lower distance endpoints')
