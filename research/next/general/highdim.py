"""Independent finite checks using rational BH and Arb upper bounds."""
from fractions import Fraction as F
from flint import arb,ctx
ctx.prec=96

def require(ok,where):
    if not ok:raise ArithmeticError(where)

def number(r):return arb(r.numerator)/r.denominator

def upper(K,q):
    h=number(q/K)
    cost=arb(0)
    for j in range(2,K+1):
        t=(2*j*h).erfcinv()*arb(2).sqrt()
        v=t*t
        beta=2/(v*(1+(1+8/v).sqrt()))
        cost+=j*h*arb(j).log()*beta*(-v*(beta+beta**2)).exp()
    return 1+(K-1)*cost

def lower(K,q):
    n=K//2-1
    h=q/K
    base=2*n+F(4*n,n+2)
    return (base*(1-(K%2)*h)+K%2)/K

def direct_bs(r,n,m):
    k=r*(n+m)
    ans=0
    for b in range(1,k+1):
        true=[b]*n+[k+1]*((r-1)*n)
        other=[]
        for j in range(1,m+1):
            a=n+j*r
            other += [a]*(r-1)+[a if b>n+(j-1)*r else k+1]
        R=max([0]+[i for i,v in enumerate(sorted(true+other),1) if v<=i])
        val=F(sum(u<=R for u in true),max(R,1))
        ans+=val
        j=max(0,(b-n+r-1)//r)
        require(val==(F(n,n+j*r) if j<=m else 0),(r,n,m,b))
    require(ans==n+sum(F(n*r,n+j*r) for j in range(1,m+1)),(r,n,m))

def odd(K):
    n=(K-3)//2
    vals=[]
    for b in range(1,K+1):
        for c in range(1,K+2):
            truth=[b]*n+[K+1]*n+[c]
            full=sorted(truth+[n+2,n+2 if b>n else K+1])
            R=max([0]+[i for i,v in enumerate(full,1) if v<=i])
            if b<=R:vals.append(F(n,max(1,R))*(1 if c<=K else K))
    # q=1/2, h=1/(2K); last bin has mass K*h.
    h=F(1,2*K)
    require(2*sum(vals)*h*h+h==lower(K,F(1,2))/2,K)

if __name__=='__main__':
    for k in range(9,50,2):odd(k)
    count=0
    for r in range(1,11):
        for n in range(1,11):
            for m in range(1,11):
                direct_bs(r,n,m)
                count+=1
    print('PASS',count,'multi-block designs and 21 odd-dimensional formulas.')
    for k in range(8,16):
        q=F(1,100) if k<=10 else F(1,200)
        if k==8:q=F(3,200)
        top=upper(k,q)
        bot=lower(k,q)
        require(top<number(bot),(k,q,top,bot))
        print(k,q,top.str(12),'<',bot)
    print('PASS finite separations')

