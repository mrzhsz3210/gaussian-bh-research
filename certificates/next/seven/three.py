"""Three alternatives with at most two directions per assigned cluster."""
from itertools import combinations_with_replacement
from functools import lru_cache
from fractions import Fraction as F
from flint import arb
from one import N,L,cdf,require
from two import profile,affine,chords,integrate,ball


def excess(a,peaks,cap):
    gap=sum(peaks)-cap
    ans=arb(0)
    for h in peaks:
        b=ball(h-gap)
        ans+=(a-b)*((a-b)/(a-ball(h))).log()-b*(ball(h)/b).log()
    return ans/(2*arb.pi()).sqrt()


def far_sum():
    # A 2+2 cluster with three assigned alternatives. d >= 4.
    peaks=[F(2,j) for j in (3,4,5)]
    eta=excess(2,peaks,F(22,15))
    m=512
    val=arb(1)
    for i in range(1,m):
        y=arb(6)*i/(5*m)
        width=sum((((2-y)*k/(2*y)).log()).max(0) for k in (1,2,3))
        val+=2*cdf(width/6)-1
    return (2*(ball(F(22,15))+eta)).max(18*val/(5*m)+ball(sum(peaks)))


def prove(a,b,r,v,D,isolated,goal):
    H=chords(a,b,r,v)
    J=chords(a,b,r,v,'diff')
    peak=arb(0)
    for k in range(L+1):
        bound=integrate(H,k) if k<N*D else isolated+integrate(J,k)
        require(bound<ball(goal),(a,b,r,v,k,bound))
        peak=peak.max(bound)
    print(a,b,r,v,goal,peak.str(12),flush=True)


def sharpen():
    w=arb(4).log()/(2*arb.pi()).sqrt()
    A=arb(3)/4
    prove(1,1,(3,),(3,4),F(11,4),A+w/(arb(11)/4-w/A),F(6,5))
    eta=excess(1,[F(2,3),F(1,4)],F(3,4))
    theta=excess(2,[F(1),F(2,5)],F(6,5))
    small=arb(11)/12
    large=arb(7)/5
    prove(1,1,(3,4),(4,),F(7,2),small+A+4*eta/7,F(9,5))
    prove(1,2,(3,4),(4,),4,(large+A+eta/2).max(small+arb(6)/5+theta/2),F(9,4))
    prove(2,2,(2,2,2),(),4,far_sum(),F(3))


def groups(n):
    return [(a,n-a) for a in range(n//2+1)]


@lru_cache(None)
def cap(a,b,r,v):
    if not a:
        return profile(0,b,r,v,'gain',F(1))
    if (a,b,r,v)==(2,2,(2,2,2),()):
        return F(3)
    bound=affine(a,b,r,v)
    if (a,b,v)==(1,1,(3,4)) and len(r)==1 and r[0]>=3:
        return min(bound,F(6,5))
    if a==1 and r==(3,4) and len(v)==1 and v[0]<=4:
        return min(bound,F(9,5) if b==1 else F(9,4))
    return bound


if __name__=='__main__':
    sharpen()
    for n in range(1,5):
        for a,b in groups(n):
            for k in range(1,4):
                x=cap(a,b,(2,)*k,(8,)*(3-k))
                require(x<3 or (a and x==3),(a,b,k,x))
    count=0
    for n in range(1,4):
        for n2 in range(1,5-n):
            for a,b in groups(n):
                for c,e in groups(n2):
                    for r in range(2,n+4):
                        for v in range(2,n2+4):
                            x=cap(a,b,(r,),(v,8))+cap(c,e,(v,),(r,8))
                            require(x<3 or ((a or c) and x==3),(a,b,c,e,r,v,x))
                            count+=1
                        for v in combinations_with_replacement(range(2,n2+4),2):
                            x=cap(a,b,(r,),v)+cap(c,e,v,(r,))
                            require(x<3 or ((a or c) and x==3),(a,b,c,e,r,v,x))
                            count+=1
    y=cap(1,1,(2,),(8,8))+2*F(3,4)
    require(y<=3,y)
    print('PASS,',count,'two-cluster combinations')
