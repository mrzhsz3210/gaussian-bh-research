"""Small-level bound on four true nulls and one alternative.
Uses integer comparisons after Arb call-price enclosures. No optimizers.
"""
from flint import ctx,arb
import numpy as np
from fractions import Fraction as F
ctx.prec=96
S=10**8
U=38400
sq2=arb(2).sqrt()

def need(cond,what):
    if not cond: raise ArithmeticError(what)

def up(x):return int((x*S).upper().ceil().unique_fmpz())

def C(x,v):
    a=(arb(int(x))/U).log()/v
    return ((a-v/2)/sq2).erfc()/2-(arb(int(x))/U)*((a+v/2)/sq2).erfc()/2

def grid(first,stop,n):
    return [a*(U*2**(p+2)//(4*n)) for p in range(first,stop) for a in range(n,2*n)]+[U*2**stop]

def node(k):
    v=arb(k)/1000
    # Use the smallest of the following meshes whose interpolation penalty is small.
    n=64 if k<100 else 32 if k<400 else 16 if k<1600 else 8
    L=5
    while not (arb(2**L)/5).log()>v*v/2+9*v/2: L+=1
    need(L<=47,L)
    xs=np.array(grid(-2,L,128),dtype=np.int64)
    calls=np.array([up(C(x,v)) for x in xs],dtype=np.int64)
    need(np.all(calls[:-1]>=calls[1:]) and calls[0]<=S and calls[-1]>=0,k)
    def upper(x):
        # Rounded-down interpolation weight toward the larger strike.
        i=np.searchsorted(xs,x,side='right')-1
        need(i.min()>=0 and i.max()+1<len(xs),'call domain')
        r=((x-xs[i])*256)//(xs[i+1]-xs[i])
        return ((256-r)*calls[i]+r*calls[i+1]+255)//256
    # A single mesh per volatility. All cut and activation boundaries included.
    peak=[]
    for b in [4*U//10,3*U//10]:
        charge=F(b,U)
        mesh=sorted(set(grid(-1,L,n)+[12*U//5,2*U]+[b*(j+1) for j in range(1,5)]))
        need(all(x%60==0 for x in mesh) and mesh[-1]==U*2**L,'mesh units')
        vec=np.array(mesh,dtype=np.int64)
        # Max over c_j >= c_{j+1}. Zero is allowed when all later caps vanish.
        # For b=.3 require c2>=2.4, i.e. a strictly active second cap.
        prev=None
        for j in [4,3,2,1]:
            mask=vec>=b*(j+1)
            if j==2:
                mask &= vec<=12*U//5 if b==4*U//10 else vec>=12*U//5
            if j==1: mask &= vec>=2*U
            c=vec[mask]
            cap=c//(j*(j+1))-b//j
            cut=c//(j+1)+b//j
            need(np.all(cut+cap==c//j),'consistency')
            lo=np.array([-up(-C(x,v)) for x in c//j],dtype=np.int64)
            vals=upper(cut)-lo
            if j==1 and b==3*U//10:vals[:]=-10*S
            if prev is not None:
                c2,cap2,val2=prev
                for start in range(0,len(c),80):
                    rows=slice(start,start+80)
                    scores=upper(cut[rows,None]+cap2)+val2-lo[rows,None]
                    scores[c[rows,None]<c2]=-10*S
                    vals[rows]=np.maximum(vals[rows],scores.max(axis=1))
            prev=(c,cap,vals)
        # Coarse mesh interpolation, 128 subdivisions per octave for calls,
        # integer 1/256 chord weights, and upper tail.
        extra=F(2,5)*F(1000,8*k)*(F(1,n*n)+F(1,128**2))+F(1,128*256)+F(1,250000)+F(2,S)
        peak.append(charge+4*(F(int(vals.max()),S)+4*extra))
    return peak

def main():
    need(arb('4.5').__truediv__(sq2).erfc()/2<arb(1)/250000,'truncation')
    need(arb(5).log()/(2*arb.pi()).sqrt()/arb('4.5')<arb('0.145'),'tail sigma')
    levels=list(range(30,200,10))+list(range(200,1000,25))+list(range(1000,4501,50))
    last=None
    worst=F(0)
    for k in levels:
        vals=node(k)
        if last is not None:
            i,prior=last
            # Up to eight calls, |d^2 C/dv^2| <= .3/v + .25.
            extra=4*8*F((k-i)**2,8*1000**2)*(F(300,i)+F(1,4))
            worst=max(worst,max(vals+prior)+extra)
            print(i,k,*[float(z) for z in vals],float(extra),float(worst),flush=True)
        last=k,vals
    need(worst<F(999,1000),worst)
    print('PASS',len(levels)-1,'intervals, upper',worst)
if __name__=='__main__':main()
