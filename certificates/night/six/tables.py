"""Arb upper tables in millionths for the projected singleton bounds."""
from fractions import Fraction as Q
from flint import arb, ctx
from math import ceil

import numpy as np

ctx.prec=80
scale=10**6
ranks=range(5)             # lambda = j / 8
rt=arb(2).sqrt()
cuts=[-200,0,4,9,16,24,32,44,60,80,96,320]  # log c3, units 1/40
M=len(cuts)-1
N=121
def require(ok):
    if not ok:raise ArithmeticError('table check failed')
def upper(x):
    return int((scale*x).upper().ceil().unique_fmpz())
def normal(x):
    return (-x/rt).erfc()/2
def layer(a,b,j=0):
    # E [(phi_ab(c W_s) - j/8)_+] by centered superlevel sets.
    top=Q(b-a,b)-Q(j,8)
    if not top:return np.zeros(N,dtype=np.int64)
    n=512
    logs=[]
    for i in range(1,n):
        y=arb(j)/8+arb(i*top.numerator)/(n*top.denominator)
        logs.append(((b-a)*(1-y)/(a*y)).log())
    def value(i):
        if not i:return ceil(top*scale)
        return upper(arb(top.numerator)/(n*top.denominator)*
                     (1+sum(2*normal(10*t/i)-1 for t in logs)))
    return np.array([value(i) for i in range(N)],dtype=np.int64)

def hinges():
    A=np.stack([layer(1,2,j) for j in ranks])
    B=layer(2,3)
    F=A[0]+B
    C=layer(1,3)
    require(all((np.diff(x,axis=-1)<=0).all() for x in [A,B,F,C]))
    # Certificate of the universal excess over 2/3.
    def surplus(a,b):
        return (1-b)*((1-b)/(1-a)).log()-b*(a/b).log()
    require((surplus(arb(1)/2,arb(1)/3)+surplus(arb(1)/3,arb(1)/6))/
            (2*arb.pi()).sqrt() < arb(51)/1000)
    return A,B,F,C

def D(s,x):
    if s==0:return arb(1) if x>=0 else x.exp()
    t=x/s
    return normal(t-s/2)+x.exp()*normal(-t-s/2)

def gate2(A,logcut):
    # M[lambda,second-rank class,distance], L[class,distance]
    P=np.stack([A,A],axis=1)
    L=np.full((2,N),scale//2,dtype=np.int64)
    for i in range(N):
        s=arb(i)/20
        L[0,i]=upper(arb(1)/2*D(s,arb(logcut)))
        if i==N-1:continue
        t=arb(i+1)/20
        require(logcut>=1)
        for j in ranks:
            a=arb(8-j)/4
            cap=(a*(1-D(t,arb(logcut)-a.log()))-(1-D(t,arb(logcut))))/2
            P[j,1,i]=min(P[j,1,i],max(0,upper(cap)))
    return P,L

def mesh(first,last,step,pieces,error):
    ns=[i for i in range(first,last+1,step)]  # distance in 1/400
    factors=[Q(1),Q(2),Q(3),Q(7,4),Q(3,2),Q(5,4),Q(3,4)]
    xs=[arb(n)/(40*pieces)for n in range(cuts[0]*pieces,cuts[-1]*pieces+1)]
    expo=[x.exp() for x in xs]
    def compute(q):
        r=arb(q.numerator)/q.denominator
        log=r.log()
        es=[x/r for x in expo]
        shift=[x-log for x in xs]
        def each(s):
            half=s/2
            def cell(x,w):
                y=x/s
                v=normal(y-half)+w*normal(-y-half)
                return int((v*scale).mid().floor().unique_fmpz()) if v.rad()<arb('1e-10') else fail()
            return [cell(x,w) for x,w in zip(shift,es)]
        return np.array([each(arb(n)/400)for n in ns],dtype=np.int64)
    def fail():
        raise ArithmeticError("Arb radius")
    one,two,three,h7,h6,h5,h3=map(compute,factors)
    main=one-three
    terms=[main]+[main+two-((8-j)*f//8) for j,f in enumerate([h7,h6,h5,one],1)]
    terms.extend([two-three,main+(scale-h3+1)//2,terms[2]+(scale-h3+1)//2])
    values=np.stack(terms)
    for i in range(len(ns)-1):
        row=(ns[i]//20)
        require(row==(ns[i+1]-1)//20)
        for tag,(l,h) in enumerate(zip(cuts,cuts[1:])):
            lo=(l-cuts[0])*pieces;hi=(h-cuts[0])*pieces
            v=values[:,i:i+2,lo:hi+1].max(axis=(1,2))
            v[-1]+=(error+7)//8  # 4.5 D coefficients for the last envelope
            yield row,tag,v+error

def make():
    A,B,F,C=hinges()
    out=np.zeros((8,M,N),dtype=np.int64)
    # Mesh cells cover [1/400,6] and log c3 in [-5,8]. The first cell
    # uses Lipschitz continuation from 1/400 to zero.
    for l,h,k,n in [(1,4,1,5),(4,20,2,5),(20,80,5,2),(80,2400,10,1)]:
        r=Q(l,400)
        sx=max(1,Q(2,5)/r)
        ss=Q(1,4)+Q(3,10)/r
        error=(sx*Q(1,40*n)**2+ss*Q(k,400)**2)/8
        if l==1:error=max(error,sx*Q(1,40*n)**2/8+Q(2,5)*r)
        # Four D terms, each with at most 2 units of final quantization error.
        pad=4*(ceil(error*scale)+2)
        for i,j,u in mesh(l,h,k,n,pad):
            out[:,j,i]=np.maximum(out[:,j,i],u)
        print('mesh',l,h,k,n,'pad',pad,flush=True)
    for i in range(N):
        for tag in range(M):
            if i==N-1:
                cap=C[i] if tag==M-1 else upper(D(arb(6),arb(cuts[tag+1])/40))
                for j in ranks:out[j,tag,i]=cap+j*scale//8 if tag==M-1 else cap
                out[5,tag,i]=min(cap,B[i])
                out[6,tag,i]=C[i]+A[0,i]
                out[7,tag,i]=C[i]+3*scale//4
            elif tag==M-1:
                # log c3 >= 8: probabilities of X <= 3 are uniformly small
                # for nearby anchors. The universal layer bound covers larger s.
                s=arb(i+1)/20
                p=normal((arb(3).log()-8)/s+s/2)
                for j in ranks:
                    out[j,tag,i]=max(out[j,tag,i],j*scale//8+min(C[i],upper(2*p/3)))
                out[5,tag,i]=max(out[5,tag,i],min(B[i],upper(p/3)))
                out[6,tag,i]=max(out[6,tag,i],upper(2*p/3))
                out[7,tag,i]=max(out[7,tag,i],scale//4+upper(2*p/3))
            elif tag==0:
                # log c3 <= -5. A_lambda and phi_23 are bounded by X.
                out[:6,tag,i]=np.maximum(out[:6,tag,i],upper(arb(-5).exp()))
                out[6:8,tag,i]=np.maximum(out[6:8,tag,i],scale//2+upper(arb(-5).exp()))
            out[6,tag,i]=min(out[6,tag,i],C[i]+A[0,i])
    require((out>0).all() and out.max()<2*scale)
    return out,A,F,C

if __name__=='__main__':
    out,A,F,C=make()
    print('PASS',out.shape,'max',out.max())
    np.savez('envelope.npz',out=out,A=A,F=F,C=C)








