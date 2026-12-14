"""Three truth coordinates, three assigned alternatives, unrestricted angular rank."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations,product
from math import lcm
from flint import arb
from one import require,cdf,C,N
from two import ball,grid
from three import excess


K=6
ranks=range(1,K+1)
states,updates=grid(3,(2,2,2),())[1:]
knots=sorted({F(i,j) for i in ranks for j in ranks if i<=j})
coeffs={
    F(0): [0,0,F(-1373,2265),0,F(-347,1812),F(-3757,9060),
           F(-917,1208),F(-37,604),0,F(-5,4),0,F(3703,2265)],
    F(4,5): [F(-73,80),0,F(-39,40),F(-41,80),F(-1,6),F(-2,3),
             F(-1,12),0,0,F(-1,4),0,F(1201,480)]
}


@lru_cache(None)
def pay(ind,mu):
    def val(ind,state):
        for j in reversed(ranks):
            k=sum(t<=j for t in ind)
            if k+sum(p<=j for p in state)>=j:
                return 60*k//j
        return 0
    return [mu.denominator*val(ind,p)-mu.numerator*sum(val((i,),p) for i in ind) for p in states]


def score(x,mu):
    L=lcm(*(t.denominator for t in x))
    a=[int(t*L) for t in x]
    knots=sorted((t*i,j) for i in ranks for j,t in enumerate(a))
    obj=[0]*len(states)
    ind=[1]*3
    t=0
    for u,j in knots:
        if u>t:
            obj=[y+(u-t)*p for y,p in zip(obj,pay(tuple(ind),mu))]
            for l,h in updates:
                if obj[h]>obj[l]:obj[l]=obj[h]
        ind[j]+=1
        t=u
    return F(obj[-1],60*mu.denominator*L)-(1-mu)*F(25,12)*sum(x)


def verify_chambers():
    vertices={(F(1),F(0),F(0))}
    for i,j in product(knots,repeat=2):
        vertices.add((F(1),i,F(0)))
        vertices.add((F(1),i,i*j))
        if j<=i:
            vertices.add((F(1),i,j))
            vertices.add((F(1),j/i,j))
    for x in vertices:
        row=[sum(min(j,s*i) for i,j in combinations(x,2)) for s in knots]
        for mu,c in coeffs.items():
            rhs=sum(u*v for u,v in zip(row,c))
            require(score(x,mu)<=rhs,(x,mu,score(x,mu),rhs))
    print('PASS, rational vertices',len(vertices))


def verify_pairs():
    def value(c,k):
        return sum(ball(v)*(2*C(s.numerator,s.denominator,k)/s.denominator-ball(s)*C(1,1,k)) for v,s in zip(c,knots))
    for mu,c in coeffs.items():
        require(all(v<=0 for v in c[:-1]),mu)
        g=value(c,5*N//2)
        require(g<(0 if mu else -arb(1)/4),g)
        if not mu:require(value(c,0)<-arb(1)/4,'endpoint')
        print('pair',mu,g.str(12))


def width(a,b,c,y):
    # Rational level-set endpoints before taking logs.
    return ((c+y)*a*b/(b-a),(1-c-y)*b)


def union(intervals):
    out=F(1)
    end=F(0)
    for l,h in sorted(intervals):
        u=max(end,l)
        if h>u:out*=h/u
        end=max(end,h)
    return out


def ratios(y):
    return (union([width(1,2,F(1,4),y)])*
            union([width(1,3,F(1,2),y),width(2,3,F(1,6),y)])*
            union([width(2,4,F(1,4),y),width(3,4,F(1,12),y)]))


def verify_isolated():
    m=30
    n=256
    eta=excess(1,[F(1,2),F(1,3),F(1,4)],F(1))
    step=arb(5)/(4*m)
    logs=[ball(ratios(F(i,4*n))).log() for i in range(n)]
    scale=10**6
    U=[scale//4]
    for j in range(1,2*m+1):
        x=sum(2*cdf(z/(2*j*step))-1 for z in logs)/(4*n)
        U.append(int((scale*x).upper().ceil().unique_fmpz()))
    top=int((scale*arb(13)/12).upper().ceil().unique_fmpz())
    V=[top]+[int((scale*(1+eta/(i*step))).upper().ceil().unique_fmpz()) for i in range(1,2*m+1)]
    def cap(a,b,c):
        _,j,k=sorted((a,b,c))
        return min(top,V[k],3*scale//4+U[j]+U[k])
    peak=0
    for triple in product(range(m+1),repeat=3):
        for nearest in [(0,0,0),(0,0,1),(0,1,2)]:
            val=sum(cap(*(t if i==h else max(m,2*m-t-1) for t,h in zip(triple,nearest))) for i in range(3))
            peak=max(peak,val)
    require(4*peak*4+13*scale<60*scale,peak)
    print('isolated sum',peak,'/',scale)


if __name__=='__main__':
    verify_chambers()
    verify_pairs()
    verify_isolated()
    print('PASS')

