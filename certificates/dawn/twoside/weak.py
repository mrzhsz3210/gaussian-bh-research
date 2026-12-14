"""Local curvature for four distinct representatives."""
from table import A, phi, tail, slabs, z, lo, hi, P

assert __debug__
R = A(9)/100
a = A(43)/10
M = (a+z[2])*R/(1-R)
assert M<z[4]
absence = 1-2*(tail(z[4]-M)+tail(z[4]+M))
factor = (-R**2*(a*a+z[2]**2)/(2*(1-R**2))).exp()
lower = A(0)
upper = sum(160*tail(A(6))*t*phi(t) for t in z[2:])
for slab in slabs():
    for x,y,w,j,k in slab:
        if y<=a: lower += 2*x*w*z[2]*phi(z[2])
        upper += y*(w*z[2]*phi(z[2])+j*z[3]*phi(z[3])+k*z[4]*phi(z[4]))
plus = absence*factor*lower
assert R*z[4]**2<1
minus = (4*phi(A(1))*R*(-R*z[4]**2).exp()/(1-R*R).sqrt()
         *upper*2/((1-R)**2*(1-3*R)))
print('pair gain x',P,lo(plus),'shared losses',hi(minus))
assert plus>A('.064') and minus<A('.058')

