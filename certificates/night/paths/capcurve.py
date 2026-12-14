from chord import *
from tables import layer
from functools import lru_cache
L=60
size=2*L+2
def take(x):
    return int((scale*x).lower().floor().unique_fmpz())

def write_tables(out):
    grid=[arb(k)/20 for k in range(-L,L+1)]
    cdf=[normal(v)for v in grid]
    lo=np.array([take(v)for v in cdf])
    hi=np.array([upper(v)for v in cdf])
    mass=lo[1:]-hi[:-1]
    require(mass.min()>=0)
    def emit(a):
        np.asarray(a,dtype='<i4').tofile(out)
    emit(mass)
    emit(hi.tolist()+[scale])
    # Capture of an interval by the part U <= r
    n=128
    widths=[((arb(2*n-k))/k).log()for k in range(1,n)]
    S=np.zeros((N,size),np.int64)
    def solve(j):
        b=[w*20/j for w in widths]
        y=[2*normal(w/2)-1 for w in b]
        def piece(r,f):
            require(all(2*r>w or 2*r<w for w in b))
            return upper((f+sum(v if 2*r>w else f-normal(r-w) for v,w in zip(y,b)))/(2*n))
        return [piece(r,f)for r,f in zip(grid,cdf)]+[upper((1+sum(y))/(2*n))]
    S[0]=(np.r_[hi,scale]+1)//2
    for j in range(1,N):S[j]=solve(j)
    require(S.min()>=0 and S.max()<=500001)
    emit(S)
    print('restricted projection done',flush=True)
    table=np.zeros((2,41,641),np.int64)
    for j in range(41):
        s=arb(j)/10
        for k in range(-320,321):
            m=arb(k)/40
            a=D(s,m)
            for r in [2,3]:
                h=a-D(s,m-arb(r).log())
                table[r-2,j,320+k]=max(0,take(h))
    emit(table)
    print('conditional lower tables done',flush=True)
def compile():
    with open('capcurve.bin','wb')as f:write_tables(f)
if __name__=='__main__':compile()


