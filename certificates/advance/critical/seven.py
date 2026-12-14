"""Exact checks for the dimension-seven counterexample. Python 3.11 stdlib."""
from fractions import Fraction as F
from itertools import product


def bh(u,v,w,a,b):
    truths = [u,u,v,v,w]
    p = sorted(truths + [a,b])
    r = max([0] + [i for i,x in enumerate(p,1) if x <= i])
    return F(sum(x <= r for x in truths),max(1,r))


def f(b):
    return F(int(b<=2)+int(b<=4),2)


def check_bins():
    count=0
    for u,v,w,fast in product(range(1,9),range(1,9),range(1,9),(False,True)):
        if fast and u<8:continue
        a=2 if fast else 4 if u>2 else 8
        b=4 if v>2 else 8
        base=f(u)+f(v)+(F(w<=2,2) if fast else int(w<=1))
        pairs=(u<=7 and v<=7)+(u<=7 and w<=7)+(v<=7 and w<=7)
        loss=F(fast and v<=2,3)
        assert bh(u,v,w,a,b)>=base-loss-2*pairs
        if pairs==0:assert bh(u,v,w,a,b)==base-loss
        count+=1
    print('PASS',count,'bin states')


def exp_lower(x,n=60):
    total=term=F(1)
    for i in range(1,n+1):
        term*=x/i
        total+=term
    return total


def constants():
    z=20
    s=F(99,100)
    assert exp_lower((1-s*s)*z*z/2)>7 and exp_lower(F(2))>4
    assert exp_lower(3-F(9,2*z*z))>7 and (F(1,2)-F(9,16*24))*225>3
    assert exp_lower(1-F(1,2*z*z))>2 and 1+F(3,z*z)<=F(101,100)
    assert 2*(F(1,3)+F(1,81))>F(69,100) # log(2) atanh expansion
    assert (1-F(2,225))**2 > F(44,7)*F(39,100)**2 # phi(2/15) > .39
    common=F(39,100)*F(100,101)*(2*F(69,100)-F(1,4))/2
    assert 1764*z/exp_lower(F(z*z,2))<F(1,1000)
    print('PASS normal tail, integration, global-null constants')
    assert F(1,10)**2/F(99,100)<F(z*z,225)
    assert s*s/6>F(9,100)
    assert (s/2-F(1,10))**2/(2*F(3,4))>F(9,100)
    loss=44*z/exp_lower(F(9,100)*z*z)
    assert loss<F(1,1000) and common/10-loss>F(1,50)
    print('PASS fixed matrix: z*(FDR-q)/h > 1/50')
    assert 1-F(15**2,2*z*z)>=F(23,32)
    assert (F(15**2-9**2,2)-F(15**4,24*z*z)-1)/9>7
    assert 2/exp_lower(F(49,2))<F(1,10**8)
    assert 7/exp_lower(s*s*81/8)<F(4,10**4)
    assert common*F(23,32*15)-6*F(4,10**4)-F(1,10**8)>F(77,10**4)
    print('PASS moving rank-two matrix: (FDR-q)/h > 77/10000')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    check_bins()
    constants()

