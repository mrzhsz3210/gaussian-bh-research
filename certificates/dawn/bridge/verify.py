"""Two-sided BH at finite levels. Run with python-flint, assertions enabled."""
from math import comb
from flint import arb,acb,ctx
from functools import cache
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'shift'))
from audit import panel

assert __debug__
ctx.prec=224
rt=arb(2).sqrt()
root=(2*arb.pi()).sqrt()
N=512
cases={203:(2,20,271,4550,32),210:(1,20,232,4615,24),
       116:(1,100,329,5153,19),83:(1,1000,442,6240,16)}

def phi(x):return (-x*x/2).exp()/root
def tail(x):return (x/rt).erfc()/2

@cache
def choose(i,j):return comb(i,j)

def powers(z,n):
    row=[1]
    for _ in range(n):row.append(row[-1]*z)
    return row

def caps(n,m,R,p,k0):
    # Probability that the remaining n-k0 true values do not trigger a
    # larger always-on rank, down to index k0. Rank index k means k+m.
    L=R-m
    H=[None]*(L+1)
    end=(1-p[R])**(n-L)
    for k in range(L,k0-1,-1):
        u=powers(p[R],L-k)
        v=powers(1-p[R],L-k)
        H[k]=end*sum(choose(n-k,j)*u[j]*v[L-k-j] for j in range(L-k+1))
        H[k]-=sum(choose(n-k,j-k)*p[j+m]**(j-k)*H[j] for j in range(k+1,L+1))
    return H

def scores(n,m,R,p,only=0):
    L=R-m
    H=caps(n,m,R,p,max(1,only))
    c=[1]
    total=0
    for k in range(1,(only or L)+1):
        z=powers(p[k],k)
        c.append(-sum(choose(k,j)*c[j]*z[k-j] for j in range(k)))
        if only and k<only:continue
        r=k+m
        w=powers(p[r],k)
        no=sum(choose(k,j)*c[j]*w[k-j] for j in range(k+1))
        if only:
            return choose(n,k)*H[k]*(no-m*w[k]/r)
        # below: caller sets flag per rank
        total+=choose(n,k)*H[k]*(k*w[k]/r if p[0]<=r else w[k]-no)
    return total

def upper_ranks(n,m,R,prob):
    out=2*tail(arb(7))
    for i in range(140):
        a,b=arb(i)/20,arb(i+1)/20
        p,q=prob(a,True),prob(b,True)
        total=arb(0)
        for j in range(R+1,n+m+1):
            k=j-m
            t=(arb(k)/n).max(p[j]).min(q[j])
            total+=choose(n,k)*t**k*(1-t)**(n-k)
        out+=2*(tail(a)-tail(b))*total.min(arb(1))
    return out

def baseline(n,m,R,prob,cut,A):
    # integrate on [-7,7] in intervals of constant signal bin
    result=arb(0)
    knots=[arb(-7)]+list(reversed(cut[m+1:R+1]))+[arb(7)]
    lim=((A+1)/2).exp()
    for i,(l,r) in enumerate(zip(knots,knots[1:])):
        def f(y):
            p=prob(y)
            p[0]=R+1-i
            return phi(y)*scores(n,m,R,p)
        result+=panel(f,l,r,19,1,lim,.46)
    return result

def moments(d):
    # table[k][l] is integral u^k (2+u)^l, 0<=u<=d, k+l<N
    table=[[d**(k+1)/(k+1) for k in range(N)]]
    for l in range(1,N//2):
        v=table[-1]
        table.append([2*x+y for x,y in zip(v,v[1:])])
    moment=[2**l*arb(50).gamma_lower(arb(l)+arb(1)/2)/arb.pi().sqrt() for l in range(N//2)]
    return [[j*choose(j-1,2*l)*(-1)**l*moment[l]*table[l][j-1-l]
            for l in range((j-1)//2+1)] for j in range(1,N)]

def gain(n,m,R,prob,cut,A,d,b,sig):
    coeff=moments(d)
    # Taylor polynomials for one difference per rank at the gate cut
    radius=arb('10.1')/A.sqrt()
    outer=arb('22.5')/A.sqrt()
    x=radius/outer
    M=(A*outer**2/2).exp()
    loss=M/outer*x**(N-1)*(N+2)/(1-x)**2/(1-x**N)
    assert loss<arb('1e-40')
    phase=[radius*acb(arb(2*j)/N).exp_pi_i() for j in range(N//2+1)]
    answer=arb(0)
    for j in range(m+1,R+1):
        y=cut[j]
        assert (d*y)**2+100*(2*d+d*d)<radius**2
        seq=[scores(n,m,R,prob(y+e),j-m) for e in phase]
        freq=acb.dft(seq+[x.conjugate() for x in seq[-2:0:-1]])
        c=powers(y,N)
        part=arb(0)
        for k,row in enumerate(coeff,1):
            assert freq[k].imag.contains(0)
            moment=sum(a*c[k-1-2*l] for l,a in enumerate(row))
            part+=freq[k].real*moment/(N*radius**k)
        # tail |t|>10 in the complex normal integral
        p=prob((1+d)*y)[R]
        assert y<0 and A*(2*d+d*d)<arb('0.997')
        h=arb('0.003')
        B=2*n*b/sig/root*((-arb('49.85')/n).exp()+2*p)**(n-1)
        tailcost=B*((arb.pi()/(2*h)).sqrt()+1/(arb(n).sqrt()*h))
        assert tailcost<arb('1e-8')
        answer+=phi(y)*(part+arb(0,(d*(loss+tailcost)).upper()))
        if j<=m+4 or j%5==0:print('rank',j,'integral',part.str(12),'tail',tailcost.str(4),flush=True)
    return answer

def check(K):
    m,l,bb,mu,R=cases[K]
    n=K-m
    q=arb(1)/l
    b=arb(bb)/1000
    sig=(1-b*b).sqrt()
    z=[None]+[rt*(1-q*i/K).erfinv() for i in range(1,K+1)]
    cut=[None]+[c-arb(mu)/1000 for c in z[1:]]
    def prob(y,whole=False):
        a=b*y
        return [None]+[tail((v-a)/sig)+tail((v+a)/sig) for v in z[1:(K if whole else R)+1]]
    A=n*b*b/(1-b*b)
    d=arb('0.996')*((1+1/A).sqrt()-1)
    print('K m q b mu R',K,m,q.str(5),b.str(7),mu,R,'d',d.str(12),flush=True)
    rare=upper_ranks(n,m,R,prob)
    neg=tail(z[K]+arb(mu)/1000)
    val=baseline(n,m,R,prob,cut,A)
    print('base',val.str(16),'ratios', (val/q).str(12),'high',(rare/q).str(8),'lower arm',(neg/q).str(8),flush=True)
    bump=gain(n,m,R,prob,cut,A,d,b,sig)
    low=(val+bump-rare-neg)/q
    print('bump',(bump/q).str(14),'result',low.str(13),flush=True)
    bound={203:19,210:6,116:37,83:103}[K]
    eps=arb('1e-12') if m==2 else arb(0)
    assert low-m*K*eps/q>1+arb(bound)/10**6
    print('PASS',K,flush=True)

if __name__=='__main__':
    for K in (map(int,sys.argv[1:]) if sys.argv[1:] else cases):check(K)
