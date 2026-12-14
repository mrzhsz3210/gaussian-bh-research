"""Verified univariate bounds for five true nulls and one alternative."""
from fractions import Fraction as Q
from flint import arb,ctx
import numpy as np
ctx.prec=96
S=10**8
U=76800
sq2=arb(2).sqrt()
# (cut regime, 80*b, gamma)
CASES=[(0,38,Q(3,8)),(1,32,Q(3,8)),(2,26,Q(3,8)),
       (1,34,Q(1,8)),(1,22,Q(3,20)),(2,18,Q(3,20))]
def require(test,why):
    if not test:raise ArithmeticError(why)
def upper(a):
    return int((S*a).upper().ceil().unique_fmpz())
def C(x,v):
    t=x.log()/v
    return ((t-v/2)/sq2).erfc()/2-x*((t+v/2)/sq2).erfc()/2
def grid(p0,L,n):
    return np.array([a*(U*2**(p+2)//(4*n)) for p in range(p0,L) for a in range(n,2*n)]+[U*2**L],np.int64)
def node(k,selected=CASES):
    v=arb(k)/1000
    L=4
    while not (arb(2**L)/6).log()>v*v/2+9*v/2:L+=1
    require(L<=46,L)
    # Call interpolation table, at least 150 subdivisions per octave.
    x=grid(-2,L,256)
    x=np.r_[np.arange(U//32,U//4,6,dtype=np.int64),x]
    tab=np.array([upper(C(arb(int(t))/U,v)) for t in x],np.int64)
    require(np.all(tab[1:]<=tab[:-1]) and 0<=tab[-1] and tab[0]<=S,'table')
    def chord(t):
        pos=np.searchsorted(x,t,side="right")-1
        require(pos.min()>=0 and pos.max()+1<len(x),'strike')
        weight=(t-x[pos])*256//(x[pos+1]-x[pos])
        return ((256-weight)*tab[pos]+weight*tab[pos+1]+255)//256
    N=160 if k<80 else 64 if k<320 else 32 if k<1250 else 16
    mesh=grid(-2,L,N)
    require(np.all(mesh%60==0),'mesh')
    lo={j:np.array([-upper(-C(arb(int(t))/(U*j),v)) for t in mesh],np.int64)
        for j in range(1,6)}
    results=[]
    for group,B,g in selected:
        b=B*U//80
        p,q=g.numerator,g.denominator
        require(b%60==0 and 8*p>=q and 8*p<=3*q,'parameters')
        raw=b*S//U-5*upper(arb(p)/q*(1-C(arb(b*q)/(U*5*p),v))) if b else 0
        raw+=6
        # All possible next active indices, including the end marker.
        nc=np.array([0],np.int64)
        ny=np.array([-b//5],np.int64)
        val=np.array([0],np.int64)
        for j in range(5,0,-1):
            mask=mesh>=U//4
            if B>0:
                if j==1:mask &= mesh>=2*U
                if j>=2 and group==0:mask &= mesh<=5*U//2
                if j<=2 and group==1:mask &= mesh>=5*U//2
                if j>=3 and group==1:mask &= mesh<=7*U//2
                if j<=3 and group==2:mask &= mesh>=7*U//2
            c=mesh[mask]
            s=c//(j+1)+b//j
            y=c//(j*(j+1))-b//j
            require(np.all(s+y==c//j),'identity')
            low=lo[j][mask]
            for t in np.where(y<0)[0]:
                if (q+p)*int(y[t]) < -p*int(s[t]):
                    split=C(arb(int(s[t])*q)/(U*(p+q)),v)
                    end=C(arb(int(-y[t])*q)/(U*p),v)
                    low[t]=-upper(-(split*(p+q)-end*p)/q)
            # For y_next below -g*s/(1+g), A=(1+g)C(s/(1+g))-g*C(-y_next/g).
            # Use exact univariate Arb enclosures for these two terms.
            neg=np.where(ny<0)[0]
            hidden=np.array([-upper(-C(arb(int(-ny[t])*q)/(U*p),v)) for t in neg],np.int64)
            bound=np.empty(len(c),np.int64)
            for start in range(0,len(c),80):
                rows=slice(start,start+80)
                z=s[rows,None]
                left=z+ny
                coef=chord(np.maximum(left,U//32))
                if len(neg):
                    # The switch threshold is at most 9*b/2 in mesh units.
                    hit=((q+p)*ny[neg] < -p*np.minimum(z,8*U))
                    if hit.any():
                        high=np.array([upper(C(arb(int(t)*q)/(U*(p+q)),v)) for t in s[rows]])
                        special=((p+q)*high[:,None]-p*hidden+q-1)//q
                        coef[:,neg]=np.where(hit,special,coef[:,neg])
                score=coef+val-low[rows,None]
                score[c[rows,None]<nc]=-10*S
                bound[rows]=score.max(axis=1)
            nc=np.r_[nc,c]
            ny=np.r_[ny,y]
            val=np.r_[val,bound]
            if j<=2:
                # Second derivative interpolation, 5 terms, times 5 variables.
                err=25*(Q(2,5)*Q(1000,8*k)*Q(5,2*N*N)+Q(1,250000))
                results.append(Q(int(raw+5*val.max()),S)+err)
    return results
def ceilq(x):
    return -(-x.numerator*S//x.denominator)
def main():
    require((arb('4.5')/sq2).erfc()/2<arb(1)/250000,'cut truncation')
    levels=list(range(10,100,10))+list(range(100,400,20))+list(range(400,4401,25))
    for k in levels:
        print(k,*[ceilq(x) for x in node(k)],flush=True)
    print(-1,*[ceilq(x) for x in node(4400,[(2,0,Q(3,8))])],flush=True)
if __name__=='__main__':main()




