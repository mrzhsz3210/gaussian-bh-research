"""At q=1/20, bracket the unique root in optimal.md and integrate the five terms."""
assert __debug__
from flint import arb,acb,ctx
ctx.prec=208
S=[(10,6,6),(-5,2,6),(-15,4,6),(1,2,2),(-6,2,5)]
z=lambda j:(1-arb(j)/60).erfinv()*arb(2).sqrt()
b=z(6)
def G(p):
    def term(i,j):
        a,d=z(i)-b,z(j)-b
        u,v=a+d,a-d
        return (-p*(b*u+u*u/4+v*v/(4*(2*p-1)))).exp()
    return sum(k*term(i,j) for k,i,j in S)
l,h=arb(1),arb(4)
assert G(l)<0 and G(h)>0
for i in range(120):
    m=(l+h)/2
    if G(m)>0:h=m
    elif G(m)<0:l=m
    else:raise ArithmeticError
p=l.union(h); r=1/p-1
def B(i,j):
    x,y=z(i),z(j)
    def f(t,analytic):
        d=1-t*t
        return (-(x*x+y*y-2*x*y*t)/(2*d)).exp()/d.sqrt(analytic=analytic)
    return arb(i*j)/14400+acb.integral(f,0,r).real/(2*arb.pi())
excess=sum(k*B(i,j) for k,i,j in S)/15
assert excess>0 and excess<arb('0.00000675')
for name,t in zip(['p','rho','excess','FDR','same rho H33'],(p,r,excess,excess+arb(1)/20,B(6,6)-2*B(3,6))):
    print(name,t.str(25))

