"""Near-angle and ordinary cases, two true pairs in dimension six."""
from cluster import M,Endpoint,EXPENSE,product,perf_counter
from pairgate import *

def envelope():
    def price(i,x):
        return ((-A*(i<=2)+B*(i==3))*(x<=3)
                +(P*(i<=2)-C*(i==3)-E*(i==4))*(x>4))
    data=np.zeros((2,7,7),dtype=np.int64)
    for i,j in product(range(1,8),repeat=2):
        for x,y in product(range(1,8),repeat=2):
            ranks=sorted([i,i,j,j,x,y])
            r=max([0]+[k for k,w in enumerate(ranks,1) if w<=k])
            f=2*((i<=r)+(j<=r))*(D//(r or 1))
            h=sum(price(a,b) for a,b in product((i,j),(x,y)))
            data[0,i-1,j-1]=max(data[0,i-1,j-1],f)
            data[1,i-1,j-1]=max(data[1,i-1,j-1],f-h)
    g=data[1,:,6]
    assert g.tolist()==[D-P,D-P,D//2,D//2,0,0,0]
    assert np.max(abs(data))<5000 and np.all(data[:,6,6]==0)
    W=data[1]-g[:,None]-g[None,:]
    base=2*data[:,:,6].sum(axis=1)
    diff=np.diff(np.diff(data,axis=1),axis=2).reshape((2,36))
    return W[:6,:6],base*R,np.minimum(diff,0).T,np.maximum(diff,0).T

W,BASE,NEG,POS=envelope()

def check(left,right,table):
    assert left.r<right.r and left.small==right.small
    lo,hi=(right,left) if left.small else (left,right)
    lower=lo.C-lo.E
    upper=hi.C+hi.E
    if left.small:lower[-1]=np.minimum(lower[-1],0)
    reference=max(6*R,6*R+int((lower[:,-1]-2*upper[:,17]).max()))
    if not left.small and left.r>=Q(1,2):
        reference=max(reference,int((18-6/left.r)*R))
    assert 6*R<=reference<=18*R
    val=BASE+lower@NEG+upper@POS
    cost=np.maximum(val[:-1],val[1:])
    if left.small:
        if not left.r:factor=12*H
        else:
            z=1/rational(left.r).sqrt()
            x=-SQRT2*normal(-z).erfcinv()
            F=2*(-x**2/2).exp()/((2*PI).sqrt()*normal(-z))
            factor=below(H*12*F/z)
    else:factor=below(H*PI*parameters(right.r)[0])
    assert 3*H<factor<18*H
    t=np.arange(M,dtype=np.int64)*factor
    idx=np.clip(N*t//(M*H)-1,0,U)
    cost[:,1]+=2*(table[idx]+2*P*R)
    net=cost.min(axis=1)
    if left.small:
        net=net[5*t<24*M*H]
    arg=int(net.argmax())
    return D*reference-int(net[arg]),arg

def run(k):
    start=perf_counter()
    band=BANDS[k]
    small=k==0
    table=gate_table(*band)
    l,r=(Q(0),Q(1,4)) if small else band[:2]
    n=0
    worst=1<<60
    def walk(left,right,depth):
        nonlocal n,worst
        g,arg=check(left,right,table)
        if g>0:
            n+=1
            worst=min(worst,g)
            print('PASS',k,left.r,right.r,g,arg,flush=True)
            return
        assert depth<16,(k,left.r,right.r,g,arg,left.E.max(),right.E.max())
        middle=Endpoint(small,(left.r+right.r)/2)
        walk(left,middle,depth+1)
        walk(middle,right,depth+1)
    walk(Endpoint(small,l),Endpoint(small,r),0)
    print('TOTAL',k,n,'min margin',worst,'units h /',D*R,
          'elapsed',round(perf_counter()-start,2),flush=True)

if __name__=='__main__':
    check_params()
    for k in range(len(BANDS)):run(k)
    print('PASS near and ordinary, endpoints and midpoint evaluations',*EXPENSE)
