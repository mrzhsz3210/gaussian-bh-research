"""Two assigned alternatives in one cluster. Unequal true group sizes."""
from functools import lru_cache
from flint import arb
from one import cdf,require,L,N
from two import chords,integrate,affine


@lru_cache(None)
def exp(x):
    return arb(x).exp()


@lru_cache(None)
def mass(a,z,s):
    # E min(1, exp(z) W_s /a).
    u=exp(z)/a
    if s==0:return u.min(1)
    t=u.log()/s
    return cdf(t-arb(s)/2)+u*cdf(-t-arb(s)/2)


@lru_cache(None)
def prob(u,s,t):
    # sup_{s<=w<=t} Phi(-u/w-w/2)
    if u>0:
        z=(2*arb(u)).sqrt().min(t).max(s)
    elif s==0:
        return arb(1)
    else:
        z=arb(s)
    return cdf(-u/z-z/2)


def verify(a,b,d,target):
    goal=arb(target)
    U=arb(a)/(a+1)+arb(a)/(a+2)
    V=arb(b)/(b+2)
    # Cover s>=3 and log(c)>=16.
    A=a*(arb((a+1)*(a+2))/(a*a)).log()/(2*arb.pi()).sqrt()
    F=arb(b)/(b+1)
    require(V+F+2*A/3<goal,(a,b,'s'))
    require(V+F+2*cdf(((arb(a+2).log()-16)/3)+arb(3)/2)<goal,(a,b,'c'))
    require(V+U+exp(-1)/(b+1)<goal,(a,b,'small'))
    tail=cdf(-arb(16)/3+arb(3)/2)
    # Rectangles in (s, log c), with one extra variable log y.
    tasks=[(0,3,-1,16,-2,16)]
    count=0
    while tasks:
        s,t,l,h,u,v=tasks.pop()
        count+=1
        m=V+F*mass(b,h,max(0,d-t))
        if m+U<goal:continue
        x=a*(mass(a,h,s)-mass(a+2,l,t))
        w=2*(a+1)*exp(l)/(a*(a+2))
        bonus=((exp(v)-w).max(0)*prob(u,s,t)).max(tail)
        if m+2*(x+bonus)<goal:continue
        require(max(t-s,h-l,v-u)>1/65536,(a,b,d,s,t,l,h,u,v,m,x,bonus))
        if v-u>max(t-s,h-l)*2:
            r=(u+v)/2
            tasks.extend([(s,t,l,h,u,r),(s,t,l,h,r,v)])
        elif h-l>t-s:
            r=(l+h)/2
            tasks.extend([(s,t,l,r,u,v),(s,t,r,h,u,v)])
        else:
            r=(s+t)/2
            tasks.extend([(s,r,l,h,u,v),(r,t,l,h,u,v)])
    print(a,b,d,target,count,flush=True)


if __name__=='__main__':
    for b in (1,2):
        require(affine(1,b,2,0)<=2,b)
    for a,b in [(1,3),(1,4),(2,3)]:
        H=chords(a,b,2,0)
        J=chords(a,b,2,0,'diff')
        for k in range(L+1):
            if k/N<(2.75 if a==2 else 3):
                require(integrate(H,k)<2,(a,b,k,'gain'))
            else:
                target=arb('2.04' if a==2 and k/N<3.5 else '1.999')
                require(integrate(J,k)+target<2,(a,b,k,'diff'))
    verify(1,3,3,'1.999')
    verify(1,4,3,'1.999')
    verify(2,3,2.75,'2.04')
    verify(2,3,3.5,'1.999')
    print('PASS, all unequal groups and 1+1')
