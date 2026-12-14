from chord import *
from tables import layer
from functools import lru_cache
from math import lcm
rules=[(2,2),(2,3),(2,4),(2,5),(2,6),(3,3),(3,4),(3,5),(3,6),(4,4),(4,5),(4,6),(4,7),(5,6),(5,7),(6,7)]
den=96
def profiles(i,j):
    l=Q(i,16)
    t=Q(j,12)
    require(4*l<=3*t and 0<t<=Q(2,3))
    def phi(x,a,b):return min(x/a,1)-min(x/b,1)
    def f(x):return max(t,phi(x,1,3),phi(x,2,3)+l)
    def g(x):return max(0,phi(x,2,3)+min(x,Q(1))/2-t)
    nodes=[Q(k,8)for k in range(25)]
    def mass(u):
        vals=list(map(u,nodes))
        slopes=[(y-x)*8 for x,y in zip(vals,vals[1:])]+[Q(0)]
        w={b:(s-r)*b*den for b,s,r in zip(nodes[1:],slopes,slopes[1:]) if s!=r}
        require(all(t.denominator==1 for t in w.values()))
        return int(vals[0]*den),{k:int(x) for k,x in w.items()}
    return mass(f),mass(g)

@lru_cache(None)
def e(i,k):
    if not k:return ceil((Q(1,2)-Q(i,16))*scale)
    s=arb(k)/20
    v=arb(i)/16
    l=(2-2*v).log()
    def sign(u):
        a=-u/s-s/2
        return 2*normal(a)-normal(a+l/s)
    a,b=arb(-1000),arb(1000)
    require(sign(a)>0 and sign(b)<0)
    for _ in range(48):
        c=(a+b)/2
        d=sign(c)
        if d>0:a=c
        elif d<0:b=c
        else:raise ArithmeticError("zero")
    return max(0,upper(D(s,b)-(1-v)*D(s,a-l)-v))

def calc(out,comb,first,last,jump,div,pad):
    ranks=sorted({a for _,u in comb for a in u})
    us=[arb(j)/(40*div) for j in range(cuts[0]*div,cuts[-1]*div+1)]
    factor=[u.exp()for u in us]
    ns=list(range(first,last+1,jump))
    def kernel(rank):
        r=arb(rank.numerator)/rank.denominator
        logt=r.log()
        shift=[u-logt for u in us]
        ratio=[x/r for x in factor]
        def f(s):
            half=s/2
            def d(u,x):
                a=u/s
                v=normal(a-half)+x*normal(-a-half)
                require(v.rad()<arb('1e-10'))
                return int((scale*v).mid().floor().unique_fmpz())
            return [d(u,x)for u,x in zip(shift,ratio)]
        return np.array([f(arb(n)/400)for n in ns],dtype=np.int64)
    mats={r:kernel(r)for r in ranks}
    require(all(x.min()>=-1 and x.max()<=scale+1 for x in mats.values()))
    for k,(a,w) in enumerate(comb):
        norm=sum(abs(v)for v in w.values())
        require(norm<8*den)
        val=a*scale+sum(v*mats[t]for t,v in w.items())
        val=-((-(val+norm*pad))//den)
        for j,(l,r)in enumerate(zip(cuts,cuts[1:])):
            b=val[:,(l-cuts[0])*div:(r-cuts[0])*div+1].max(1)
            for i,n in enumerate(ns[:-1]):
                require(n//20==(ns[i+1]-1)//20)
                out[k,j,n//20]=max(out[k,j,n//20],int(max(b[i],b[i+1])))

def build_all():
    comb=[q for ij in rules for q in profiles(*ij)]
    rates=np.array([[e(i,k) for k in range(N)] for i,j in rules],np.int64)
    out=np.zeros((len(comb),M,N),np.int64)
    for l,h,jump,div in [(1,4,1,5),(4,20,2,5),(20,80,5,2),(80,2400,10,1)]:
        r=Q(l,400)
        a=max(1,Q(2,5)/r)
        b=Q(1,4)+Q(3,10)/r
        err=(a*Q(1,40*div)**2+b*Q(jump,400)**2)/8
        if l==1:err=max(err,a*Q(1,40*div)**2/8+Q(2,5)*r)
        pad=ceil(err*scale)+2
        calc(out,comb,l,h,jump,div,pad)
        print('surplus',l,h,'unit pad',pad,flush=True)
    for k,(a,w)in enumerate(comb):
        out[k,0,:]=np.maximum(out[k,0,:],ceil(Q(a,den)*scale)+upper(arb(-5).exp()))
        for i in range(N-1):
            s=arb(i+1)/20
            val=upper(normal((arb(3).log()-8)/s+s/2))
            out[k,-1,i]=max(out[k,-1,i],ceil(Q(a+sum(w.values()),den)*scale)+val)
        for j in range(M):
            out[k,j,-1]=ceil(Q(a,den)*scale)+(upper(D(arb(6),arb(cuts[j+1])/40))if j+1<M else scale)
    require(out.min()>0 and out.max()<2*scale)
    require(rates.min()>=0 and rates.max()<=scale//2)
    return rates,out
if __name__=='__main__':
    with open('surplus.bin','wb')as f:
        for a in build_all():a.astype('<i4').tofile(f)


