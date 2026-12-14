"""Exact radial path bounds for two true directions, two or three alternatives."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from flint import arb
from one import C, L, N, require


def ball(q):
    return arb(q.numerator)/q.denominator


@lru_cache(None)
def grid(n,r,v):
    # Scalar arguments are the two-alternative case. v=0 means both assigned.
    if isinstance(r,int):
        r,v=((r,2),()) if not v else ((r,),(v,))
    K=n+len(r)+len(v)
    axes=[range(K+1,l-1,-1) for l in r]+[range(1,min(l,K+1)+1) for l in v]
    states=list(product(*axes))
    updates=[]
    stride=1
    for axis in reversed(axes):
        size=len(axis)
        updates.extend((i,i-stride) for i in range(len(states)) if (i//stride)%size)
        stride*=size
    return K,states,updates


@lru_cache(None)
def rates(a,b,r,v,kind,i,j):
    K,states,_=grid(a+b,r,v)
    def rate(i,j,state):
        for s in range(K,0,-1):
            n=a*(i<=s)+b*(j<=s)
            if n+sum(p<=s for p in state)>=s:
                return 420*n//s
        return 0
    def get(state):
        f=rate(i,j,state)
        if kind=='diff':
            f-=rate(i,K+1,state)+rate(K+1,j,state)
        return f
    return [get(state) for state in states]


def profile(a,b,r,v,kind,x):
    # Values on the rational grid, in units 1/(420 * denominator).
    p,q=x.numerator,x.denominator
    K,states,updates=grid(a+b,r,v)
    knots=sorted([(s*q,0) for s in range(1,K+1)]+[(s*p,1) for s in range(1,K+1)])
    obj=[0]*len(states)
    i=j=1
    t=0
    for u,axis in knots:
        if u>t:
            pay=rates(a,b,r,v,kind,i,j)
            obj=[x+y*(u-t) for x,y in zip(obj,pay)]
            for l,h in updates:
                if obj[h]>obj[l]:
                    obj[l]=obj[h]
        t=u
        i+=axis==0
        j+=axis==1
    base=0 if kind=='diff' else a+b*x
    return F(obj[-1],420*q)-base


@lru_cache(None)
def chords(a,b,r,v,kind='gain'):
    K=grid(a+b,r,v)[0]
    X=[F(0)]+sorted({F(i,j) for i,j in product(range(1,K+1),repeat=2)})
    Y=[profile(a,b,r,v,kind,x) for x in X]
    slope=[(w-y)/(u-x) for x,u,y,w in zip(X,X[1:],Y,Y[1:])]
    tail=profile(b,a,r,v,kind,F(0))
    slope.append(tail)
    weights={x:h-g for x,h,g in zip(X[1:],slope,slope[1:]) if h!=g}
    return Y[0],tail,weights


def affine(a,b,r,v):
    # A line above all radial chords, with a strict gap on an open interval.
    f0,tail,weights=chords(a,b,r,v)
    X=[F(0)]+list(weights)
    Y=[f0+tail*x+sum(c*min(x,u) for u,c in weights.items()) for x in X]
    intercept=max(y-tail*x for x,y in zip(X,Y))
    require(any(y<intercept+tail*x for x,y in zip(X,Y)),(a,b,r,v))
    return intercept+tail


def integrate(chord,k):
    f0,tail,w=chord
    return ball(f0+tail)+sum(ball(c/F(x.denominator))*C(x.numerator,x.denominator,k+(c<0)) for x,c in w.items())


def constant(a,v):
    # Isolated group bound min(A, B/s), s the distance to the assigned alternative.
    lower=a+(v<=a+1)
    A=arb(a)*(a+2-lower)/(a+2)
    ranks=[a+2] if v<=a+2 else [a+1,a+2]
    B=sum(a*(arb(j)/lower).log() for j in ranks)/(2*arb.pi()).sqrt()
    return A,B


def isolated(a,b,v,d):
    A,B=constant(a,v)
    D,E=constant(b,v)
    if d>B/A+E/D:
        return (A+E/(d-B/A)).max(D+B/(d-E/D))
    return A+D


def sharpen(a,b,v,goal):
    H=chords(a,b,2,v)
    J=chords(a,b,2,v,'diff')
    top=arb(0)
    for k in range(L+1):
        bound=integrate(H,k)
        if not bound<ball(goal):
            bound=isolated(a,b,v,arb(k)/N)+integrate(J,k)
        require(bound<ball(goal),(a,b,v,k,bound))
        top=top.max(bound)
    print('strict',a,b,v,goal,top.str(12))
    return goal


def verify():
    improvements={(1,1,3):F(1),(1,2,3):F(1),(1,2,4):F(3,2),(2,3,8):F(2)}
    for (a,b,v),goal in improvements.items():
        sharpen(a,b,v,goal)

    def groups(n):
        return [(a,n-a) for a in range(n//2+1)]

    def cap(a,b,r,v):
        if not a:
            return F(b*(2-(v<=b+1)),b+2)
        x=affine(a,b,r,v)
        return min(x,improvements.get((a,b,v),x))

    count=0
    for n in range(1,6):
        for a,b in groups(n):
            require(cap(a,b,2,8)<=2,(a,b))
            for n2 in range(1,6-n):
                for c,e in groups(n2):
                    for r,v in product(range(2,n+3),range(2,n2+3)):
                        count+=1
                        x=cap(a,b,r,v)+cap(c,e,v,r)
                        require(x<=2,(a,b,c,e,r,v,x))
                        if x==2 and not (a or c):
                            require((b,e,r,v)==(2,2,4,4),(b,e,r,v))
    print('PASS,',count,'paired configurations')


if __name__=='__main__':
    verify()
