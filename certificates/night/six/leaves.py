"""Price three isolated truth contributions and bound their sum by projection."""
from verify import here,scale,write,run,TemporaryDirectory,Path
from tables import require,make,N,cuts
from spectrum import data
from excess import excess
from independent import order,load,path_check,pricing
from scan import bounds
from mixed import cap_table
from io import StringIO
import numpy as np

fine=[-200,0,1,2,4,7,12,20,32,52,80,320]
standard=((5,8),(7,10),(9,13),(12,17))

def prep(path,classes=standard):
    old=cuts[:]
    try:
        cuts[:]=fine
        tables=make()
        write(path,tables)
        with open(path,"ab")as f:
            tab=np.array(cap_table(1,N-1)[0],np.int64)
            require(tab.min()>=0 and tab.max()<scale)
            tab.astype('<i4').tofile(f)
        for v in classes:data(v,path,tables)
        with open(path,"ab")as f:
            np.array([666667+excess(k)for k in range(N)],dtype='<i4').tofile(f)
    finally:
        cuts[:]=old

def build():
    require(bounds[4:]==(30,44,55,70,90))
    with TemporaryDirectory(dir=here) as tmp:
        path=Path(tmp)/"rates.bin"
        exe=Path(tmp)/"check3.exe"
        run(["g++","-std=c++17","-O3","-ftrapv",here/"leaves.cpp","-o",exe],check=True)
        prep(path)
        txt=run([exe,path],check=True,stdout=-1,text=True).stdout
    z=np.loadtxt(StringIO(txt),delimiter=',',dtype=np.int64)
    require(z.shape==(125,4))
    require(np.array_equal(z[:,:3],np.indices((5,)*3).reshape(3,-1).T))
    require(z[:,3].min()>=1400000 and z[:,3].max()<=2500000)
    return z[:,3].reshape((5,)*3)

def check(values):
    prices=np.full((9,9,9),2500000,dtype=np.int64)
    prices[4:,4:,4:]=values
    r=np.loadtxt(here/"residual.csv",delimiter=",",dtype=np.int64,skiprows=1)
    require(len(r)==1023 and r.max()<=8 and r.min()>=0)
    for k in [3,4]:
        rows=load(f'leaves{k}.csv')
        path_check(rows,-k)
        flat=r[:,order].reshape(-1,6)
        gain=prices[tuple(flat[:,3:].T)]
        base=3*k*gain+(16*scale-15*k*scale//2)
        gap=np.full(len(flat),10**10,dtype=np.int64)
        for t in pricing(rows[:,:,:12]):
            cost=sum(t[i,flat[:,i]]for i in range(6))
            gap=np.minimum(gap,base+12*cost)
        q=gap.reshape(len(r),-1).min(1)
        print("PASS factor",k,"/4 excluded",sum(q<0),"largest upper margin",q[q<0].max(),"/",12*scale)
        r=r[q>=0]
    content="12,13,14,23,24,34\n"+"".join(",".join(map(str,z))+"\n"for z in r)
    path=here/"after_leaves.csv"
    if path.exists():require(path.read_text(encoding="ascii")==content)
    else:path.write_text(content,encoding="ascii")
    print("remaining",len(r),np.bincount(r[:,0]))

if __name__=="__main__":
    check(build())
