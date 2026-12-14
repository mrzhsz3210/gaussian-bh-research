"""K=5, three true nulls. Endpoint tables and verified interpolation."""
from functools import lru_cache
from itertools import product
from pathlib import Path
import subprocess
import tempfile
from flint import arb
import numpy as np
from tail import S, ROOT, TS, PAIRS, weights, compressed, up
from k5 import require, oracle, switch

N, L = 8192, 8192


def rounded(seq, ceil):
    return np.array([up(t) if ceil else -up(-t) for t in seq], dtype=np.int64)


def pair(h,z):
    factor=1/(2*h*N)
    cells=[]
    for i in range(5):
        for j in range(i,5):
            a=(z[i]+z[j])**2/8
            b=(z[i]-z[j])*(z[i]-z[j])/8
            def slope(x):
                return x.sqrt()+1/x.sqrt()
            g=slope(a) if i==j else slope(a).max(slope(b))
            deriv=arb.pi()*(-(a+b)).exp()*g/(4*h)
            err=10*deriv/(8*N*N)
            cells.append((i,j,2*a,2*b,err))
    total=[arb(i+1) for i,j,*_ in cells]
    lo=np.zeros((N+1,5,5),dtype=np.int64)
    hi=lo.copy()
    for k in range(N+1):
        if k:
            p=(arb(2*k-1)/(2*N)).cos_pi()
            u,v=-1/(1+p),-1/(1-p)
            for pos,(_,_,a,b,_) in enumerate(cells):
                total[pos]-=(a*u+b*v).exp()*factor
        for pos,(i,j,_,_,err) in enumerate(cells):
            lo[k,i,j]=lo[k,j,i]=max(0,-up(err-total[pos]))
            hi[k,i,j]=hi[k,j,i]=min((i+1)*S,up(total[pos]+err))
    require(np.all(hi>=lo),'endpoint table')
    return lo[1:],hi[:-1]


@lru_cache(4)
def endpoint(k):
    h=(arb(k)/1000/arb(2).sqrt()).erfc()/2
    z=[-(2*i*h).erfcinv()*arb(2).sqrt() for i in range(1,6)]
    require(z[-1]<-1 and z[0]>=-11,'thresholds')
    return h,z,*pair(h,z)


def pad(h,z,h2):
    err=np.zeros((5,5),dtype=np.int64)
    D=(h/h2).log()
    lam=[(-x*x/2).exp()/(i*h*(2*arb.pi()).sqrt()) for i,x in enumerate(z,1)]
    for i,j in product(range(5),repeat=2):
        x=-(z[i]+z[j])/2
        l=(lam[i]*lam[j]).sqrt()
        d=abs(z[i]-z[j])
        c=(arb((i+1)*(j+1))/(2*arb.pi()*arb(1).exp())).sqrt()
        bound=c*(2/(l*x)+(2*d).max(d*d/x)/(2*l**3))
        err[i,j]=up(bound*D*D/8)
    require(np.all((err>=0)&(err<S)), "interpolation pad")
    return err


def geometry(z,h):
    g=np.zeros((N+1,3),dtype=np.int64)
    g[0]=S
    r=[(-t*t/2).exp()/(h*(2*arb.pi()).sqrt()) for t in z]
    ws=[2*r[0]-r[1],2*r[1]-r[0]-r[2],4*r[2]/3-r[3]]
    for i in range(1,N//2):
        f=1/((arb(i)/N).tan_pi()*arb(8).sqrt())
        g[i]=[min(S,up((f*v).erf())) for v in ws]
    return g


def tables(w,lo,hi):
    tab=compressed(w,lo,hi)
    delta=(hi[:,2,3:]-lo[:,1,3:]-lo[:,0,3:]).sum(axis=1)
    delta[:N//2]=0
    delta=np.maximum(delta,0)
    t=np.array([[v[i]+v[j] for v in TS] for i,j in PAIRS])
    tab[:,:192]+=delta[:,None]*t.reshape(1,192)*20
    y=np.pad(lo,((0,0),(1,0),(1,0)))
    Y=np.pad(hi,((0,0),(1,0),(1,0)))
    mass=y[:,1:,1:]+y[:,:-1,:-1]-Y[:,1:,:-1]-Y[:,:-1,1:]
    require(np.all(mass<=S), "cell masses")
    return tab,np.maximum(mass,0)


def constants(w):
    D=[]
    for b in product(range(1,7),repeat=3):
        base=120*(oracle(b)-sum(oracle([i]) for i in b))
        val=sum((w[:,m,b[i]-1,b[j]-1] for m,(i,j) in enumerate(PAIRS)
                 if max(b[i],b[j])<=5),np.zeros(64,dtype=np.int64))
        require(base.denominator==1,b)
        val-=base.numerator
        for k,t in enumerate(TS):
            val[k]-=20*sum(t[i] for i in range(3) if b[i]==1
                           and (sum(v<=4 for v in b)>1 or 6 not in b))
        D.append(val)
    D=np.array(D)
    require(np.all((D>=0)&(D<=2000)),"slack")
    co=[(arb(i)/N).cos_pi() for i in range(N+1)]
    phi=rounded([(((arb(i)/L)/arb(2).sqrt()).erf()+1)/2 for i in range(-6*L,6*L+1)],False)
    require(np.all((phi>=0)&(phi<=S)),"Gaussian CDF")
    return rounded(co,False),rounded(co,True),phi,D


def check(w,arrays,d,a,b):
    h,z,lo,hi=endpoint(a)
    h2,z2,lo2,hi2=endpoint(b)
    err=pad(h,z,h2)
    tab,mass=tables(w,lo-err,hi+err)
    tab2,mass2=tables(w,lo2-err,hi2+err)
    with (Path(d)/'table.bin').open("wb") as f:
        np.array([N,S],dtype=np.int64).tofile(f)
        geometry(z,h).tofile(f)
        np.maximum(tab,tab2).tofile(f)
        rounded(z2,False).tofile(f)
        rounded(z,True).tofile(f)
        for arr in arrays:arr.tofile(f)
        np.minimum(mass,mass2).tofile(f)
    result=subprocess.run([str(Path(d)/'check.exe')],cwd=d,capture_output=True,text=True)
    if result.returncode==0 and result.stdout.startswith("PASS "):
        return [(a,b,result.stdout.strip())]
    require(result.returncode==1 and "Unresolved" in result.stdout and b-a>1,
            (a,b,result.returncode,result.stdout,result.stderr))
    c=(a+b)//2
    return check(w,arrays,d,a,c)+check(w,arrays,d,c,b)


def batch(rows):
    w=weights()
    arrays=constants(w)
    with tempfile.TemporaryDirectory() as d:
        exe=str(Path(d)/"check.exe")
        subprocess.run(["g++","-O3","-std=c++17","-DFINITE",str(ROOT/"tail.cpp"),"-o",exe],check=True)
        results=[]
        for a,b in rows:
            results.extend(check(w,arrays,d,a,b))
        return results


if __name__=="__main__":
    from concurrent.futures import ProcessPoolExecutor
    switch()
    require(5*(arb(2325)/1000/arb(2).sqrt()).erfc()/2>arb(1)/20,"q=0.05")
    rows=[(i,min(i+step,b)) for a,b,step in
          ((2325,2400,5),(2400,2600,10),(2600,3000,20),(3000,3700,25),(3700,10000,40))
          for i in range(a,b,step)]
    print("START",len(rows),"initial intervals",flush=True)
    start,truth,direction,count=2325,0,0,0
    with ProcessPoolExecutor(max_workers=2) as pool:
        for results in pool.map(batch,[rows[:107],rows[107:]]):
            for i,j,line in results:
                require(i==start and i<j,(start,i,j))
                print(i,j,line,flush=True)
                start=j
                truth+=int(line.split()[1])
                direction+=int(line.split()[4])
                count+=1
    require(start==10000,"interval coverage")
    print("PASS 2.325 <= z <= 10, FDR/h <= 4.999,",count,"intervals,",
          truth,"truth boxes,",direction,"direction boxes")
