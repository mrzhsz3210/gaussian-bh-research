"""Continuum certificate for the fixed rank-two example, using Arb."""
from fractions import Fraction as F
from itertools import product
from functools import lru_cache
from flint import arb,acb,ctx
ctx.prec=112

def require(ok,where):
    if not ok:raise ArithmeticError(where)

def pointwise():
    for u,v,w in product(range(1,10),range(1,9),range(1,9)):
        true=[u,u,v,v,w]
        p=true+[2 if u==9 else 4 if u>2 else 8,4 if v>2 else 8]
        k=max(r for r in range(8) if sum(x<=r for x in p)>=r)
        actual=F(sum(x<=k for x in true),max(k,1))
        base=F(sum(int(t<=2)+int(t<=4) for t in (u,v)),2)
        base+=F(w<=2,2) if u==9 else F(w<=1)
        if u==9 and v<=2:base-=F(1,3)
        for kind,y in enumerate((v,w)):
            for i,j,c in terms[kind]:
                if u<=i and y<=j:base+=F(c,60)
        loss=F(5,4) if v<=7 and w<=7 else F(0)
        require(abs(actual-base)<=loss,(u,v,w))
    print('PASS 576 BH states, absolute remainder <= 5/4 on {V,W <= q}')

terms=[[(2,2,4),(2,5,-12),(5,2,-12),(2,6,-10),(6,2,-10),
        (4,6,-30),(6,4,-30),(6,6,40)],
       [(2,4,-15),(2,5,-6),(4,5,-30),(5,1,-60),(5,5,36)]]
a,b,d=arb(41)/100,arb(14)/100,arb(45)/100
Q=lambda x:(x/arb(2).sqrt()).erfc()/2
default=a,b,d
def joint(x,y,r):
    def f(t,analytic):
        D=1-t*t
        return (-(x*x+y*y-2*t*x*y)/(2*D)).exp()/D.sqrt(analytic=analytic)
    return Q(x)*Q(y)+acb.integral(f,0,r).real/(2*arb.pi())

@lru_cache(None)
def data(zval,review=False):
    a,b,d=(arb(9)/20,arb(1)/6,arb(0)) if review else default
    z=arb(zval.numerator)/zval.denominator
    h=Q(z)
    x=[None]+[(2*h*i).erfcinv()*arb(2).sqrt() for i in range(1,7)]
    plus=joint(x[2],d,-b)/(2*h)
    minus=joint(x[1],d,-b)/h+joint(x[2],d,-a)/(3*h)
    for r,items in zip([a,b],terms):
        for i,j,c in items:
            value=joint(x[i],x[j],r)*abs(c)/(60*h)
            if c>0:plus+=value
            else:minus+=value
    return plus,minus,h

def verify(l,r,depth=0,*,model=False,floor=15):
    pl,ml,h=data(l,model)
    pr,mr,g=data(r,model)
    lb=(pr-ml-arb(245)*h/4)/7
    if lb>arb(floor)/10**6:
        return 1,depth
    require(depth<22,(l,r,lb))
    c=(l+r)/2
    i,s=verify(l,c,depth+1,model=model,floor=floor)
    j,t=verify(c,r,depth+1,model=model,floor=floor)
    return i+j,max(s,t)

def tail():
    require(b/(1-b*b).sqrt()>arb('.14'),'gain')
    require((b*(1+arb(2)/64)+d/8)/(1-b*b).sqrt()<arb('.21'),'slope')
    require(a*arb('.98')/(1-a*a).sqrt()>arb('.44'),'mistiming')
    require(arb('.95')*((1-a)/(1+a)).sqrt()>arb('.6'),'pair')
    require(arb('.56')*arb('.14')/(1+arb(3)/64)>arb('.07'),'prefactor')
    ratio=lambda t:(-32*(arb(t)**2-arb('.21')**2)).exp()
    loss=2*ratio('.44')/(3*arb('.44'))+84*ratio('.6')/arb('.6')+1764*ratio(1)
    require(loss<arb('.02'),'tail')
    print('PASS z >= 8, normalized loss incl. all-null <',loss.str(12))

if __name__=='__main__':
    pointwise()
    tail()
    left=F(534,100)
    require(arb('3e-7')<7*data(left)[2]<arb('4e-7'),'q range')
    print('PASS 5.34 <= z <= 8, leaves and depth',verify(left,F(8)))
    print('FDR/q > 1.000015 > 1 + 36 q')
    z=(2*arb('1e-7')/7).erfcinv()*arb(2).sqrt()
    l=F(int((z*10**8).floor().unique_fmpz()),10**8)
    r=l+F(1,10**8)
    require(arb(l.numerator)/l.denominator<z<arb(r.numerator)/r.denominator,'z')
    margin=arb(245)*data(l)[2]/4
    lo=(data(r)[0]-data(l)[1]-margin)/7
    hi=(data(l)[0]-data(r)[1]+margin)/7
    require(lo>arb('0.00014') and hi<arb('.00016'),(lo,hi))
    print('q = 1e-7, FDR/q - 1 between',lo.str(12),'and',hi.str(12))


