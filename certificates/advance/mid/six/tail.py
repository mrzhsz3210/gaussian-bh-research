"""Tail certificate for three true nulls and three monotone alternatives."""
from pathlib import Path
from itertools import product
from concurrent.futures import ProcessPoolExecutor
import subprocess
import tempfile
from flint import arb,ctx
import numpy as np
assert __debug__
ctx.prec=96
N,S=2048,10**7
ROOT=Path(__file__).resolve().parent

def oracle(b):
    return max([0]+[120*i//(i+m) for i,k in enumerate(sorted(b),1) for m in range(4) if k<=i+m])

def weights():
    W=np.loadtxt(ROOT/'weights.txt',dtype=np.int64).reshape(10,3,6,6)
    assert np.max(abs(W))<=240
    T=np.loadtxt(ROOT/'tie.txt',dtype=np.int64)
    assert np.all(T==T.T) and T[6,6]==0 and 6*T[6].sum()==882
    for b in product(range(1,8),repeat=3):
        val=sum((W[:,i,b[i]-1,b[(i+1)%3]-1] for i in range(3) if b[i]<=6 and b[(i+1)%3]<=6),np.zeros(10,dtype=np.int64))
        assert np.all(val>=oracle(b)-sum(oracle([k]) for k in b)),b
        assert sum(T[b[i]-1,b[(i+1)%3]-1] for i in range(3))>=oracle(b)
    W=np.concatenate([W,np.tile(T[:6,:6]-T[6,:6]-T[:6,6,None],(1,3,1,1))])
    D=W.transpose(1,0,2,3).reshape(33,6,6)
    for axis in (1,2):D=-np.diff(D,axis=axis,append=0)
    return D.reshape(33,36).T

def up(x):
    return int((S*x).upper().ceil().unique_fmpz())

def mills(i,d,D):
    w=arb(i).log()
    def bounds(l,h):
        b,B=1-D*h,1-d*l
        assert b>arb('0.83')
        r,R=b,B+13*D/b
        for m in range(12,0,-1):r,R=b+m*d/R,B+m*D/r
        return b,B,r,R
    _,_,z,Z=bounds(0,0)
    if i==1:return arb(0),arb(0),arb(1),arb(1),z,Z
    l,h=w/(1+D),w/(1-2*D*w).sqrt()
    for _ in range(6):
        b,B,r,R=bounds(l,h)
        l=l.max((w-(Z/r).log())/(1-d*l/2))
        h=h.min((w-(z/R).log())/(1-D*h/2))
    assert l<h
    return l,h,*bounds(l,h)

def tables(a,b,sub=4):
    d,D=arb(a)/10**5,arb(b)/10**5
    p={i:mills(i,d,D) for i in range(1,7)}
    cells=[]
    root=(2*arb.pi()).sqrt()
    for i in p:
        for j in range(i,7):
            u,U,c,C,r,R=p[i];v,V,f,F,s,H=p[j]
            assert i==j or v>U
            cells.append((i,j,(i*j*r*s).sqrt()/root,(i*j*R*H).sqrt()/root,(c+f)**2/32,(C+F)**2/32,
                          (v-U)**2/2 if i<j else 0,(V-u)**2/2 if i<j else 0))
    lo=np.zeros((N,6,6),dtype=np.int64);hi=np.zeros_like(lo)
    step=arb(8)/(N*sub)
    low,high=d.sqrt()/2,D.sqrt()/2
    assert 11*high<arb.pi()/2
    T=(11*low).tan()/low if a else arb(11)
    tail=6*(-p[6][2]**2*T*T/8).exp()
    lower=[arb(0) for _ in cells];upper=[tail for _ in cells]
    for k in range(11*N//8-1,-1,-1):
        for m in range(k*sub,(k+1)*sub):
            x=step*(2*m+1)/2
            t=(x*low).tan()/low if a else x
            T=(x*high).tan()/high
            y,Y=t*t,T*T
            w,W=1/Y,1/y
            for l,(_,_,c,C,h,H,f,F) in enumerate(cells):
                lower[l]+=step*c*(-H*Y-F*W).exp()
                upper[l]+=step*C*(-h*y-f*w).exp()
        if k<N:
            x=step*k*sub
            for l,(i,j,c,C,h,H,f,F) in enumerate(cells):
                err=step*C*(-h*x*x).exp()
                hi[k,i-1,j-1]=hi[k,j-1,i-1]=min(i*S,up(upper[l]+err))
                if k:
                    lo[k-1,i-1,j-1]=lo[k-1,j-1,i-1]=max(0,-up(err-lower[l]))
    assert np.all(hi>=lo)
    w=[arb(0)]+[i*arb(i).log() for i in range(1,5)]
    coef=[(w[i]-2*w[i-1]+w[i-2])/p[i][4]/arb(8).sqrt() for i in (2,3,4)]
    costs=np.empty((3*N+1,3),dtype=np.int64)
    costs[0]=S
    for k in range(1,3*N+1):
        x=arb(2*k)/N
        t=(x*low*2).tan()/(2*low) if a else x
        if 2*x*low>=arb.pi()/2:costs[k]=0
        else:costs[k]=[min(S,up((g/t).erf())) for g in coef]
    assert np.all(np.diff(costs,axis=0)<=0)
    return lo,hi,costs

def run(row):
    a,b=row
    W=weights()
    lo,hi,costs=tables(a,b)
    tab=hi.reshape(-1,36)@np.maximum(W,0)+lo.reshape(-1,36)@np.minimum(W,0)
    tab[:,10]+=132*S
    iso=(hi[:,0,4]+hi[:,0,5]+1)//2
    with tempfile.TemporaryDirectory() as td:
        with open(Path(td)/'tail.bin','wb') as f:
            costs.tofile(f)
            np.column_stack([tab,iso]).tofile(f)
        r=subprocess.run([str(ROOT/'tail.exe')],cwd=td,capture_output=True,text=True)
    return a,b,r.stdout.strip()

if __name__=='__main__':
    assert 3*(1/(arb(156)/1000).sqrt()).erfc()>arb(1)/1000
    rows=[(i,i+50) for i in range(0,7800,50)]
    start=total=0
    with ProcessPoolExecutor(max_workers=3) as pool:
        for a,b,result in pool.map(run,rows):
            print(a,b,result,flush=True)
            assert a==start and b>a and result.startswith("PASS ")
            start=b
            total+=int(result.split()[1])
    assert start==7800
    print("PASS all",len(rows),"segments, boxes",total)
