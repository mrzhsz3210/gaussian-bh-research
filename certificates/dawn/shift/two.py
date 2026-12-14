"""Two-sided single-signal critical regime: two certified lower bounds.
Each result is normalized by h = q/K (h/2 for each tail).
"""
from math import comb
from flint import arb,acb,ctx
assert __debug__
ctx.prec=208
rt=arb(2).sqrt()
tol=arb('3e-10')

def integral(n,D,offset=None):
    K=n+1
    logs=[None]+[arb(j).log() for j in range(1,K+1)]
    den=rt*D
    loc=[None]+[(D*D/2-t)/den for t in logs[1:]]
    def piece(b,l,r):
        assert l<r
        last=K if b<=K else n
        m=[j-int(j>=b) for j in range(last+1)]
        rows=[[(j,m[j]-m[i],comb(n-m[i],m[j]-m[i])) for j in range(i+1,last+1)] for i in range(last+1)]
        pay=[None]+[arb(m[j])*comb(n,m[j])/j for j in range(1,last+1)]
        def fun(t,analytic):
            pwr=[None]*(last+1)
            tails=[None]*(last+1)
            y=t/den
            total=0
            for i in range(last,0,-1):
                p=(y+loc[i]).erfc()/2
                v=[acb(1)]
                for _ in range(m[i]):v.append(v[-1]*p)
                pwr[i]=v
                tails[i]=1-sum(c*pwr[j][e]*tails[j] for j,e,c in rows[i])
                total+=pay[i]*v[-1]*tails[i]
            return total*t.exp()
        z=acb.integral(fun,l,r,rel_tol=tol,abs_tol=tol)
        assert z.is_finite() and z.imag.contains(0)
        return z.real
    if offset is None:
        val=piece(2,arb(-20),arb(72))
    else:
        x=D*D/2+logs[2]+offset
        val=piece(2,x-logs[2],arb(72))+piece(K+1,arb(-20),x-logs[K])
        for b in range(3,K+1):
            val+=piece(b,x-logs[b],x-logs[b-1])
    error=(-arb(20)).exp()+n*K*((72-logs[K]-D*D/2)/den).erfc()/2
    assert error<arb('3e-9')
    val+=arb(0,error.upper())
    assert val.rad()<arb('1e-6')
    print('n',n,'D',D.str(6),'offset',offset.str(6) if offset is not None else 'always','I',val.str(16),flush=True)
    return val

def main():
    D=arb(533)/100
    plus=integral(43,D)
    minus=integral(43,D,-arb(62)/100)
    ratio=(plus+minus)/88
    print('iid K=44 ratio',ratio.str(16),flush=True)
    assert ratio>arb('1.00047')
    D=arb(532)/100
    tau=D*D/42
    step=arb(45)/100
    plus=integral(42,D)
    top=bottom=arb(0)
    for j,c in enumerate([1,-8,18,-8,1],-2):
        w=c*((j*step)**2/(2*tau)).exp()
        top+=w*integral(42,D,-arb(622)/1000+j*step)
        bottom+=w
    assert bottom>0
    ratio=(top/bottom+plus)/86
    print('centered K=43 kernel ratio',ratio.str(16),flush=True)
    assert ratio>arb('1.00008')
    print('PASS two-sided examples')
if __name__=='__main__':main()
