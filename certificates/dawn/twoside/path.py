"""Every positive entry has a price, whatever else is rejected."""
from table import A, P, lo, z, tail
from functools import reduce

step = 200
grid = [(A(i)/step,A(i+1)/step,tail(A(i)/step)-tail(A(i+1)/step))
        for i in range(-4*step,step)]
def gain(a,b):
    sa,sb = (1-a*a).sqrt(),(1-b*b).sqrt()
    stop = (1-b)*z[4]/sb
    ans = A(0)
    for u,v,mass in grid:
        if not v<stop: break
        p = [None,None]+[160*tail((x-sb*v)/b) for x in z[2:]]
        t = [None,None]+[160*tail((x-sa*u)/a) for x in z[2:]]
        # Smallest (1-p_l/l)/(l-k) at k=1 and smallest t_(k+1)/(kl) at l=4.
        ans += mass*reduce(A.min,[(1-p[l]/l)/(l-1) for l in range(2,5)] +
                           [t[k+1]/(4*k) for k in range(1,4)])
    return lo(ans)

if __name__=='__main__':
    assert __debug__
    todo = [(A(5)/8,A(1997)/2000)]
    low = P
    count = 0
    while todo:
        a,b = todo.pop()
        count += 1
        value = gain(a,b)
        if value>163*P//10000:
            low = min(low,value)
        else:
            assert b-a>A('1e-9'),(a,b,value)
            mid = (a+b)/2
            todo.extend([(a,mid),(mid,b)])
    print('boxes',count,'positive lower x',P,low)
    assert low>5*(325*P//100000)+2*P//100000
    grid = [(u,v,mass) for u,v,mass in grid if v<=0]
    edge = A(1997)/2000
    truncated = gain(edge,edge)
    print('boundary, -4 through 0, lower x', P, truncated)
    assert truncated>169*P//10000
    z0 = z[4]
    delta = (1-edge)*z0*z0
    assert (delta+4*(2*delta).sqrt())/edge < A('.45')
    assert z0>A('1.95')
    assert (1+2*(1-edge)/edge)/z0**2 < A('.27')
    assert 2*(A(5)/8)*A('.83')/(1+A(5)/8)>A('.60')

