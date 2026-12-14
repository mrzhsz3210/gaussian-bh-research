"""Contract one cluster of almost identical absolute normal statistics."""
from table import A, z, phi, tail, lo, hi, P
assert __debug__
dmax = (A(3)/1000).sqrt()
smin = (1-dmax*dmax/4).sqrt()
a = A(5)/8/smin
assert a<1 and 2*(A(1997)/2000)**2-1 > A(5)/8
assert 2*dmax < z[4]
total = A(0)
for k in range(1,4):
    v = (z[k]-z[k+1])/dmax
    b = z[k]*dmax/2
    val = phi(z[k])/smin*(b*b/2).exp()*(phi(v-b)-(v-b)*tail(v-b))
    assert val>0
    total += val
print('one sign loss per unit spread x',P,hi(total))
for n in [2,3,4]:
    val = A(0)
    for j in range(200):
        u,v = A(j)/100,A(j+1)/100
        x = (z[n]+v*dmax/2)/smin
        prob = A(1)
        if n<4:
            assert z[4]*a<x
            t = (z[4]-a*x)/(1-a*a).sqrt()
            if not t>v: break
            assert z[4]>v
            prob -= (4-n)*(tail((t*t-v*v).sqrt())+tail(z[4]-v))
            if not prob>0: break
        val += (phi(u)-phi(v))*phi(x)*prob
    print('size',n,'gain/(size-1) x',P,lo(val/(n-1)))
    assert val/(n-1)>2*total
