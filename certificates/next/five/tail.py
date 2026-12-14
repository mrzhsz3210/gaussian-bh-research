"""Three true hypotheses and two alternatives, a uniform small-level certificate."""
from itertools import product
from pathlib import Path
import subprocess
import tempfile

from flint import arb
import numpy as np
from k5 import oracle, require, switch

ROOT = Path(__file__).resolve().parent
N, S = 4096, 10**7
TS = list(product((0, 1, 2, 5), repeat=3))
PAIRS = ((0, 1), (1, 2), (0, 2))


W = np.array([[40,40,40,50,60,60], [40]*6, [40,40,40,30,24,20],
              [50,40,30,30,24,15], [60,40,24,24,24,0], [60,40,20,15,0,0]])


def weights():
    require(6*W[5].sum() == 810 and np.array_equal(W, W.T), "tie")
    w = np.loadtxt(ROOT/"weights.txt", dtype=np.int64).reshape(64, 3, 5, 5)
    require(np.max(abs(w)) <= 500, "weights")
    for b in product(range(1, 7), repeat=3):
        require(sum(int(W[b[i]-1,b[j]-1]) for i,j in PAIRS)>=120*oracle(b),b)
        resid = 120*(oracle(b)-sum(oracle((i,)) for i in b))
        cost = sum((w[:, m, b[i]-1, b[j]-1] for m, (i, j) in enumerate(PAIRS)
                    if b[i] <= 5 and b[j] <= 5), np.zeros(64, dtype=np.int64))
        require(resid.denominator == 1, b)
        for k, t in enumerate(TS):
            extra = sum(t[i] for i in range(3) if b[i] == 1
                        and (sum(v <= 4 for v in b) > 1 or 6 not in b))
            require(resid.numerator + 20*extra <= int(cost[k]), (b, t))
    print("PASS 216 triples x 65 pair majorants", flush=True)
    return w


def up(x):
    return int((S*x).upper().ceil().unique_fmpz())


def mills(i, d, D):
    w = arb(i).log()
    a = (1-2*D*w).sqrt()
    lo, hi = w/(1+D), w/a
    require(a > arb("0.98") and hi/2 < 1/(1+2*D), "quantile")
    for _ in range(4):
        lo = w/(1+D*(1/a-lo/2))
        hi = w/(1+d*(1/(1+2*D)-hi/2))
    b,B=1-D*hi,1-d*lo
    r,R=b,B+5*D/b
    for m in (4,3,2,1):
        r,R=b+m*d/R,B+m*D/r
    return lo, hi,b,B,r,R

def scaled(d,D,sub=3):
    p={j:mills(j,d,D) for j in range(1,6)}
    cells=[]
    root=(2*arb.pi()).sqrt()
    for i in p:
        for j in range(i,6):
            u,U,a,A,r,R=p[i]
            v,V,b,B,s,Q=p[j]
            low=(i*j*r*s).sqrt()/root
            high=(i*j*R*Q).sqrt()/root
            require(high<arb("2.04") and (i==j or v>U),"density")
            cells.append((i,j,low,high,(a+b)**2/32,(A+B)**2/32,
                          (v-U)**2/2 if i<j else 0,(V-u)**2/2 if i<j else 0))
    lo = np.zeros((N, 5, 5), dtype=np.int64)
    hi = np.zeros_like(lo)
    step=arb(8)/(N*sub)
    lower=[arb(0) for _ in cells]
    upper=[arb("0.0000002") for _ in cells]
    delta,Delta=d.sqrt()/2,D.sqrt()/2
    for k in range(3*N//2-1,-1,-1):
        for m in range(k*sub,(k+1)*sub):
            x=step*(2*m+1)/2
            t=(x*delta).tan()/delta if d>0 else x
            T=(x*Delta).tan()/Delta
            y,Y=t*t,T*T
            w,W=1/Y,1/y
            for l,(i,j,c,C,a,A,b,B) in enumerate(cells):
                lower[l]+=step*c*(-A*Y-B*W).exp()
                upper[l]+=step*C*(-a*y-b*w).exp()
        if k<N:
            x=step*k*sub
            for l,(i,j,c,C,a,A,b,B) in enumerate(cells):
                err=step*C*(-a*x*x).exp()
                hi[k,i-1,j-1]=hi[k,j-1,i-1]=min(i*S,up(upper[l]+err))
                if k:
                    lo[k-1,i-1,j-1]=lo[k-1,j-1,i-1]=max(0,-up(err-lower[l]))
    require(np.all(hi >= lo), "CDF")
    rs=[p[i][4] for i in (2,3,4)]
    c=arb(8).sqrt()
    ws=[2*arb(2).log(),3*arb(3).log()-4*arb(2).log(),4*(arb(4)/3).log()]
    table=np.empty((N+1,3),dtype=np.int64)
    table[0]=S
    for k in range(1,N+1):
        x=arb(8*k)/N
        table[k]=[min(S,up((v/(c*r*x)).erf())) for v,r in zip(ws,rs)]
    return lo,hi,table


def compressed(w, lo, hi):
    # Mixed differences first, so each cumulative probability is used only once.
    m = np.zeros((197, 5, 5), dtype=np.int64)
    m[194:] = W[:5,:5]-W[:5,5,None]-W[None,5,:5]
    m[:192] = w.transpose(1, 0, 2, 3).reshape(192, 5, 5)
    m[192, 3, 2:4] = -60
    for axis in (1, 2):
        m = -np.diff(m, axis=axis, append=0)
    m[192, 2, 2] -= 20
    m[193, 3, 4], m[193, 2, 4] = 60, -40
    m = m.reshape(197, 25).T
    return hi.reshape(-1,25)@np.maximum(m,0)+lo.reshape(-1,25)@np.minimum(m,0)


def prepare(path, w, data):
    lo, hi, helper = data
    tab = compressed(w, lo, hi)
    with path.open("wb") as f:
        np.array([N, S],dtype=np.int64).tofile(f)
        helper.tofile(f)
        tab.tofile(f)


def run(args):
    folder, w, a, b = args
    with tempfile.TemporaryDirectory() as d:
        prepare(Path(d)/"table.bin", w, scaled(arb(a)/100000, arb(b)/100000))
        result = subprocess.run([str(Path(folder)/"tail.exe")], cwd=d, capture_output=True, text=True)
        require(result.returncode == 0 and result.stdout.startswith("PASS "),
                (a,b,result.stdout,result.stderr))
        return a,b,result.stdout.strip()


if __name__=="__main__":
    from concurrent.futures import ProcessPoolExecutor
    require(5*(-arb(50)).exp()<arb(1)/S, "negative correlations")
    require(5*(-arb(18)*arb("0.98")**2).exp()<arb("0.0000002"), "x=12")
    switch()
    w=weights()
    with tempfile.TemporaryDirectory() as folder:
        exe=str(Path(folder)/"tail.exe")
        subprocess.run(["g++","-O3","-std=c++17",str(ROOT/"tail.cpp"),"-o",exe],check=True)
        rows=[(folder,w,i,min(i+step,b)) for a,b,step in ((0,420,30),(420,700,20),(700,1000,10))
              for i in range(a,b,step)]
        start=truth=direction=0
        with ProcessPoolExecutor(max_workers=2) as pool:
            for a,b,line in pool.map(run,rows):
                print(a,b,line,flush=True)
                require(a==start and b>a, (a,b))
                start=b
                truth+=int(line.split()[1])
                direction+=int(line.split()[4])
        require(start==1000, start)
        print("PASS z >= 10, FDR/h <= 4.999,",len(rows),"intervals,",truth,"truth boxes,",direction,"direction boxes")
