"""A fixed positive definite 27-dimensional one-shift witness, q=10^-6.
Integrate only over -4 <= Z <= 9. Remaining mass cannot lower the FDR.
"""
from math import comb
from flint import arb, acb, ctx
assert __debug__
ctx.prec=160
K=27
n=K-1
q=arb(1)/10**6
rho=arb(17)/25
sigma=(1-rho**2).sqrt()
mu=9
rt=arb(2).sqrt()
norm=(2*arb.pi()).sqrt()
z=[None]+[rt*(1-2*r*q/K).erfinv() for r in range(1,K+1)]
tol=arb('1e-11')

def integrand(b):
    last=K if b<=K else n
    m=[r-int(r>=b) for r in range(last+1)]
    # The probability of a feasible last rank is found by backward subtraction.
    cases=[[(j,m[j]-m[i],comb(n-m[i],m[j]-m[i])) for j in range(i+1,last+1)]
           for i in range(last+1)]
    cost=[None]+[arb(comb(n,m[r])*m[r])/r for r in range(1,last+1)]
    def pdf(t,analytic):
        tail=[None]*(last+1)
        power=[None]*(last+1)
        mean=rho*t
        total=0
        for i in range(last,0,-1):
            p=((z[i]-mean)/(sigma*rt)).erfc()/2
            row=[acb(1)]
            for _ in range(m[i]):row.append(row[-1]*p)
            power[i]=row
            tail[i]=1-sum(c*power[j][e]*tail[j] for j,e,c in cases[i])
            total+=tail[i]*row[-1]*cost[i]
        return total*(-t*t/2).exp()/(norm*q)
    return pdf

def main():
    lower=arb(0)
    for b in range(2,K+2):
        a=arb(-4) if b==2 else mu-z[b-1]
        c=arb(9) if b>K else mu-z[b]
        assert a<c
        ball=acb.integral(integrand(b),a,c,rel_tol=tol,abs_tol=tol)
        assert ball.is_finite() and ball.imag.contains(0)
        lower+=ball.real
        print('gate',b,'contribution',ball.real.str(14),flush=True)
    print('truncated FDR/q',lower.str(16),'null upper ratio',(1+comb(K,2)*q).str(14))
    assert lower>arb('1.0006')>1+comb(K,2)*q
    print('PASS explicit one-shift example')
if __name__=='__main__':main()
