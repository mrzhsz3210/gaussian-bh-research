"""Two pairs, two arbitrary monotone alternatives. Scales and gate bounds."""
from cluster import arb, PI, SQRT2, normal, Q, rational, np, R, upward
from functools import lru_cache
assert __debug__

D=3000
A,B,P,C,E=570,506,9,6,81
L=(arb(3)/2).log()
N=32
H=1<<20
U=6*N

def below(x):
    return -upward(-x)

def root(f):
    # Both profiles have a derivative whose sign changes just once.
    # f is positive below the root and negative above it.
    l,r=arb(-100),arb(100)
    assert f(l)>0 and f(r)<0
    for _ in range(47):
        m=(l+r)/2
        y=f(m)
        if y>0:l=m
        else:
            assert y<0
            r=m
    return l,r

def passmax(s,a=A):
    if s==0:return arb(B)
    assert s>0 and 2*a>B
    d=L/s
    l,r=root(lambda x:B*normal(x+d)-(a+B)*normal(x))
    return 3*B*normal(r+s+d)-2*(a+B)*normal(l+s)

def failmax(s):
    if s==0:return arb(2*P)
    assert s>0
    d=L/s
    e=arb(2).log()/s
    l,r=root(lambda x:E*normal(x+e)-(E-C)*normal(x+d)-(P+C)*normal(x))
    return 2*(P+C)*normal(-l-s)+3*(E-C)*normal(-l-s-d)-4*E*normal(-r-s-e)

def minpass(s,w):
    return normal(-w)-(s*w+s*s/2).exp()*normal(-w-s)

def parameters(q):
    h=rational(q)/6
    x=lambda i:-SQRT2*(2*i*h).erfcinv()
    m=lambda i:i*h*(2*PI).sqrt()*(x(i)**2/2).exp()
    return 1/m(3),-x(2),m(4)/m(3),m(6)/m(3)

@lru_cache(1)
def failcross():
    # Bounds the first pair for threshold at or above T.
    tab=np.empty((113,U),dtype=np.int64)
    for i in range(U):
        tab[0,i]=B*R
        for j in range(1,len(tab)):
            t=arb(36+5*j)/100
            assert t>L
            tab[j,i]=upward(B*R*normal((L-t)*N/(i+1)))
    return tab

def gate_table(qlo,qhi,lam,ratio):
    F,Z,ratio0,_=parameters(qhi)
    assert ratio0<rational(ratio)
    upper=None if not qlo else parameters(qlo)[0]
    grid=[arb(i)/N for i in range(U+1)]
    s=[arb(8).min(x if not qlo else x*(1+(x/upper)**2/3)) for x in grid]
    profiles={}
    for a in [A,270,360,450]:
        profiles[a]=np.array([upward(R*passmax(x,a)) for x in s],dtype=np.int64)
    pm=profiles[A]
    qm=np.array([upward(R*failmax(x/rational(ratio))) for x in s],dtype=np.int64)
    assert all(np.all((p>0)&(p<=600*R)) for p in [qm,*profiles.values()])
    # V[j,w] is a lower bound for R times the mean early pass rate.
    diam=5*N
    vals=np.zeros((U+1,2*diam+2),dtype=np.int64)
    for j in range(1,U+1):
        for k in range(-diam,diam+1):
            vals[j,k+diam]=max(0,below(R*minpass(s[j],arb(k)/N)))
    assert np.all(vals<=R)
    # Simultaneous upper bound on w, using bins of the larger angle.
    sec=[]
    for i in range(16):
        l,r=PI*i/32,PI*(i+1)/32
        x=upward(H*r/r.sin())
        y=below(H*rational(lam)*((l/2).tan()/l if i else arb(1)/2))
        assert 0<x<=2*H and 0<y<H
        sec.append((x,y))
    # Right angles or larger: the second pass rate is at least its marginal.
    mean=[]
    for i in range(U):
        g=grid[i+1]/F
        mean.append(Z*g.cos() if g<PI/2 else arb(0))
    out=np.zeros((U,U+1),dtype=np.int64)
    obtuse=np.zeros(U,dtype=np.int64)
    first=failcross()
    vs=np.arange(U+1,dtype=np.int64)
    den=200*H*np.maximum(vs,1)
    u2=(np.arange(1,U+1,dtype=np.int64)**2)[:,None]
    for j in range(len(first)):
        h=np.minimum(pm[:U],first[j])
        if j+1<len(first):
            T=41+5*j
            Y=2*N*N*T+100*u2
            # N*w <= [x(2N^2 T+100(i+1)^2)-200y j'^2]/(200H j')
            num=np.maximum.reduce([x*Y-200*y*vs**2 for x,y in sec])
            assert np.max(abs(num))<2**55
            k=np.clip(-((-num)//den)+diam,0,2*diam+1)
            v=vals[vs,k]
            second=np.minimum(pm,B*R-2*A*v)
            for a,prof in profiles.items():
                if a!=A:second=np.minimum(second,prof-2*(A-a)*v)
            marginal=np.array([max(0,below(R*normal(z-arb(T)/(100*F)))) for z in mean])
        else:
            second=pm
            marginal=np.zeros(U,dtype=np.int64)
        out=np.maximum(out,h[:,None]+second)
        obtuse=np.maximum(obtuse,h-(2*A-B)*marginal)
    out+=qm[:U,None]+qm-2*P*R
    obtuse+=qm[:U]-2*P*R
    tail=2*(pm[-1]+qm[-1])-2*P*R
    cap=max(0,int(tail),int(obtuse.max()))
    assert np.max(abs(out))<2000*R
    # If u+v>=m/N, sum of clipped bin numbers is at least min(m-1,U).
    ans=np.full(U+1,cap,dtype=np.int64)
    for i in range(U):
        np.maximum.at(ans,np.minimum(U,i+vs[i:]),out[i,i:])
    ans=np.maximum.accumulate(ans[::-1])[::-1]
    print('GATE',qlo,qhi,'cap',cap,'sample',ans[3*N::N//2].tolist(),flush=True)
    return ans

BANDS=[
    (0,Q(1,40),Q(91,100),Q(21,20)),
    (Q(1,50),Q(7,100),Q(88,100),Q(107,100)),
    (Q(7,100),Q(1,5),Q(84,100),Q(11,10)),
    (Q(1,5),Q(2,5),Q(78,100),Q(115,100)),
    (Q(2,5),Q(63,100),Q(70,100),Q(5,4)),
]

def check_params():
    # For q below 1/100 use M'(x)<M(x)^2 and M(x2)/M(x3)>0.94.
    f,z,r,k=parameters(Q(1,100))
    h=arb(1)/600
    x=-SQRT2*(4*h).erfcinv()
    assert f*2*h*(2*PI).sqrt()*(x*x/2).exp()>arb(94)/100
    assert (1-L*arb(94)/100)/f**2<arb(9)/100
    for l,r,lam,ratio in BANDS:
        l=max(Q(1,100),l)
        for i in range(256):
            low=l+(r-l)*i/256
            high=l+(r-l)*(i+1)/256
            assert parameters(high)[1]>rational(lam)*parameters(low)[0]
    f,z,r,k=parameters(Q(1,40))
    assert f>arb(258)/100 and k<arb(111)/100
    assert normal(-arb(2))<arb(1)/40

if __name__=='__main__':
    check_params()
    for band in BANDS:
        gate_table(*band)

