"""Far-angle sign certificate. Read pairs.md for the analytic reductions."""
from itertools import combinations_with_replacement
from near22 import W
from pairgate import (arb,A,B,P,C,E,D,L,PI,R,np,check_params,passmax,failmax,
                      minpass,normal,below)
assert __debug__

def overlaps():
    # Negative correlation: sum over all upper sets of 6 by 6 bin pairs.
    target=np.zeros_like(W)
    target[:3,:3]=-D
    target[3:,3:]=D
    assert int(np.max(abs(W)))<=D
    margins=[]
    for k in combinations_with_replacement(range(7),6):
        mask=np.arange(6)>=np.array(k[::-1])[:,None]
        if mask.any():margins.append(int((target-W)[mask].sum()))
    assert len(margins)==923 and min(margins)>0
    print('negative',len(margins),'sets, margin',min(margins))
    # Positive: bound each initial rectangle for the density with
    # its monotone separable weights removed.
    assert arb(24)/5/(arb(111)/100)>arb(43)/10
    assert np.all(W[:2,:4]<0) and np.all(W[:2,4:]>0)
    assert np.all(W[:2,2:].sum(axis=1)<0) and np.array_equal(W,W.T)
    m=32
    S=np.repeat(np.repeat(W,m,axis=0),m,axis=1)
    weight=np.full(S.shape,R,dtype=np.int64)
    for i,j in zip(*np.nonzero(S<0)):
        i,j=int(i),int(j)
        if min(i,j)==0:w=0
        else:
            t=(arb(max(i,j)+1)/min(i,j)).log()*10/43
            w=max(0,below(R*(-t*t/2).exp()))
        assert 0<=w<=R
        weight[i,j]=w
    assert (6*m)**2*R*D<2**60
    pref=(weight*S).cumsum(0).cumsum(1)
    margin=-int(pref[2*m-1:,2*m-1:].max())
    assert margin>0
    print('positive',m,'subdivisions, integer prefix margin',margin)

def direct(x):
    return passmax(x)+failmax(x*20/21)

def partition():
    x=lambda n:arb(n)/100
    # Angular comparison for a shared rank-3 threshold.
    # (u_min, u_max, lower bound v, threshold, coefficient removed)
    assert x(258)*PI/2>x(405)
    for i,j,k,t,delta in [(0,10,405,250,3),(10,50,405,250,15),
                           (50,100,380,230,30),(100,130,350,190,60),
                           (130,150,330,125,120),(150,160,320,100,150)]:
        assert k<=min(405,480-j)
        u,h,v,y=x(i),x(j),x(k),x(t)
        threshold=L+y*h
        w=arb(-100)
        for m in range(32):
            l,r=PI*m/64,PI*(m+1)/64
            a=(threshold+h*h/2)*r/r.sin()/v
            b=x(91)*v*((l/2).tan()/l if m else arb(1)/2)
            w=w.max(a-b)
        low=minpass(v,w)
        assert passmax(u)+B<2*A*low
        m=w+arb(4).log()/v
        assert m<y and PI*h<2*v
        assert B*normal(-y)<2*delta*arb(3)/4*normal(-m)
        if i:
            cost=passmax(v,A-delta)+failmax(u*20/21)+failmax(v*20/21)
            assert cost<2*P
        print('angular',i,j,k,'threshold',t,'removed',delta,'PASS')
    assert direct(x(160))+direct(x(280))<2*P
    assert 2*direct(arb(2))<2*P
    print('upper angular ranges PASS')

def endpoint():
    s=arb(47)/10
    assert passmax(s,A-3)+failmax(s*20/21)+2*P*(-arb(1)/4).exp()<2*P
    l=arb(21)/20
    r=arb(67)/100
    assert l*(arb(1)/2+(l*arb(2).log()+arb(1)/4+2)/s**2)<r
    k=C*((arb(3)/2)**(1-r)-1)+E*(arb(2)**(1-r)-(arb(3)/2)**(1-r))-P
    assert k>arb(9)/10
    assert arb(1)/2+1/(4*s**2)<arb(53)/100
    g=(1+arb(A-3)/B).log()/L
    assert g*s>2
    assert g-1-1/(s*(g*s-1))-L/s**2>arb(4)/5
    assert 3*B*(L/s)*(L/s+1/((g-1)*s))<48
    assert 48*normal(-4*s/5)<arb(18)/10*normal(-53*s/100)
    print('nearly aligned PASS, cost coefficient',k.str(10))

if __name__=='__main__':
    check_params()
    overlaps()
    partition()
    endpoint()
    print('PASS far-angle case')

