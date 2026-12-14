"""Numerical cross-check via the conditional normal integral with Acb enclosures."""
import subprocess
from pathlib import Path
from flint import arb,acb,ctx
from functools import lru_cache
ctx.prec=144
rt=arb(2).sqrt()
norm=(2*arb.pi()).sqrt()
def norminv(x):return -(2*x).erfcinv()*rt
def cdf(x):return (-x/rt).erfc()/2
@lru_cache(None)
def width(j):
    q=[arb(k)/10**8/5 for k in (0,1,10000,500000,2000000,5000000)]
    l,r=divmod(j,64)
    if r==0:return q[l]
    a=1/norminv(q[l])**2 if l else arb(0)
    b=1/norminv(q[l+1])**2
    return cdf(-8/((64-r)*a+r*b).sqrt())
@lru_cache(None)
def stats(j,i):
    h=width(j)
    x=norminv(h*i)
    return x,(x*x/2).exp()*h*norm
def integral(j,i,t,w):
    if j==0:
        delta=(t/i).log()/w
        return i*cdf(delta-w/2)+t*cdf(-delta-w/2)
    x,_=stats(j,i)
    y=norminv(width(j)*t)
    _,m=stats(j,1)
    b=m*w/2
    rho=(1-b*b)/(1+b*b)
    den=(2*b)/(1+b*b)
    fac=(-x*x/2).exp()/(norm*width(j))
    def integrand(v,_):
        return (v*(x-v/2)).exp()*cdf((y-rho*(x-v))/den)
    out=acb.integral(integrand,0,10,rel_tol=2**-64,abs_tol=2**-64,eval_limit=60000)
    # Remaining mass is <= i exp(-50) since x<0.
    result=out.real*fac+arb(0,5*arb(-50).exp())
    assert result.rad()<arb('1e-12'),(j,i,t,w,result)
    return result
def main():
    assert __debug__
    exe=Path('run')/'samples.exe'
    subprocess.run(['g++','-std=c++17','-O3','-ffp-contract=off','-fno-fast-math','-ftrapv','samples.cpp','-o',exe],check=True)
    lines=subprocess.check_output([exe,'run/table.bin'],text=True).splitlines()
    worst=0
    for index,row in enumerate(lines,1):
        a,b,c,k,value,lo,hi=row.split()
        j,i,t,k=map(int,(a,b,c,k))
        r,s=divmod(k,128*65536)
        w=(1+arb(s)/(128*65536))*arb(2)**(r-28)
        y=integral(j,i,arb(t)/10**7,w)
        assert (int(lo)==0 or int(lo)<=y*10**7) and (int(hi)>=min(t,i*10**7) or y*10**7<=int(hi)),(index,row,y)
        err=abs(y-arb(float(value)))
        assert err<arb('1e-6')
        worst=max(worst,int((err*10**12).upper().ceil().unique_fmpz()))
        if index%90==0:print('checked',index,'samples')
    assert len(lines)==900
    print('PASS. Largest absolute discrepancy on 900 samples <=',worst,'/ 10^12')
if __name__=='__main__':main()

