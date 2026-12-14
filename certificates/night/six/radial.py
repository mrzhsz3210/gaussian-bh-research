"""Uniform separation at 2.2 via the nearest truth to each alternative."""
from verify import here,scale,TemporaryDirectory,Path,run
from leaves import fine,prep
from independent import order,load,pricing,path_check
from tables import N,arb,D,upper,normal,require,layer
import numpy as np

classes=((7,8),(7,9),(9,13),(12,17))
def remainder(k,j,uppercut=None):
    s=arb(k)/20
    r=arb(j)/8
    if k==0:return upper(arb(1)/2-r)
    h=(2*(1-r)).log()
    def sign(u):
        a=-u/s-s/2
        return 2*normal(a)-normal(a+h/s)
    if uppercut is not None:
        x=arb(uppercut)
        if sign(x)>0:return upper(D(s,x)-(1-r)*D(s,x-h)-r)
    l,v=arb(-300),arb(300)
    require(sign(l)>0 and sign(v)<0)
    for _ in range(46):
        m=(l+v)/2
        a=sign(m)
        if a>0:l=m
        elif a<0:v=m
        else:raise ArithmeticError()
    return upper(D(s,v)-(1-r)*D(s,l-h)-r)

def bump(m,k):
    if m==10 or k==120:return 250000
    a=arb(fine[m+1])/40-(arb(9)/4).log()
    if a>=0:return 250000
    return upper(normal(a*20/(k+1))/4)

def append(path):
    r=np.array([[remainder(k,j)for k in range(N)]for j in [1,2,3]])
    q=np.array([[bump(m,k)for k in range(N)]for m in range(11)])
    y=np.tile(layer(1,3,4),(11,1))
    log3=(arb(3)/4).log()
    mass=((arb(3)/2).log()-(arb(4)/3).log())/2
    for m in range(10):
        u=arb(fine[m+1])/40
        for k in range(1,N):
            s=arb(k)/20
            p=s/2+(log3-u)/s
            if p>0:
                y[m,k]=min(y[m,k],upper(mass*(-p*p/2).exp()/(s*(2*arb.pi()).sqrt())))
    with open(path,"ab")as f:
        for a in r,q,y:
            require(a.min()>=0 and a.max()<=500000)
            a.astype('<i4').tofile(f)

def clipped(k,low):
    if not k:return 0
    if k>=N:return 500000
    s=arb(k)/20
    l=arb(low)
    if l<=s*s/2+arb(2).log():return 500000
    return upper(D(s,l)-D(s,l-arb(2).log()))

def augment(path):
    dat=np.fromfile(path,dtype='<i4')
    shift=(8*11+10+2+3)*N+N*N
    size=(5*3+3+4*11+4*3)*N
    require(len(dat)==shift+4*size+N)
    for a,t in enumerate(classes):
        h=dat[shift+a*size:shift+(a+1)*size]
        P=h[:15*N].reshape(5,3,N)
        R=h[-12*N:].reshape(4,3,N)
        for p,x in enumerate(t):
            for k in range(N):
                q=clipped(k+1,x)
                for j in range(4):
                    z=(q*(4-j)+3)//4
                    P[j,p+1,k]=min(P[j,p+1,k],z)
                    R[j,p+1,k]=min(R[j,p+1,k],z)
                    if j:R[j,p,k]=min(R[j,p,k],remainder(k,j,x))
    require(dat.min()>-10**6 and dat.max()<3*10**6)
    dat.tofile(path)
    append(path)

def build():
    with TemporaryDirectory(dir=here)as tmp:
        path=Path(tmp)/"rates.bin"
        exe=Path(tmp)/"radial.exe"
        run(["g++","-std=c++17","-O3","-ftrapv",here/"radial.cpp","-o",exe],check=True)
        prep(path,classes)
        augment(path)
        run([exe,path],check=True)

def check():
    r=np.loadtxt(here/"after_leaves.csv",delimiter=",",skiprows=1,dtype=np.int64)
    t=r[r[:,0]>=5]
    require(len(r)==883 and len(t)==37 and t.min()>=5 and t.max()<=8)
    flat=t[:,order].reshape(-1,6)
    margin=np.full(len(flat),10**12,dtype=np.int64)
    for k in [82,85,88]:
        rows=load(f"radial{k}.csv")
        path_check(rows,weight=k)
        for z in pricing(rows[:,:,:12]):
            cost=sum(z[i,flat[:,i]]for i in range(6))
            margin=np.minimum(margin,4*(100-k)*scale+3*k*(1882000-2*scale)+300*cost)
    margin=margin.reshape(len(t),-1).min(1)
    require(margin.max()<0)
    print("PASS excluded",len(t),"largest upper margin",margin.max(),"/",300*scale)
    remaining=r[r[:,0]<5]
    data="12,13,14,23,24,34\n"+"".join(",".join(map(str,z))+"\n"for z in remaining)
    path=here/"after_radial.csv"
    if path.exists():require(path.read_text(encoding="ascii")==data)
    else:path.write_text(data,encoding="ascii")
    print("remaining",len(remaining),np.bincount(remaining[:,0]))

if __name__=="__main__":
    build()
    check()
