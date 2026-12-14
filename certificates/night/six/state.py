"""Price the shared third-rank failure interval jointly with three singletons."""
from radial import fine,classes,prep,augment,TemporaryDirectory,Path,run,here,arb,D,upper,normal,require
from fineprice import check
from tables import N
import numpy as np

def extra(path):
    common=np.full((N,11,11),8000000,dtype=np.int64)
    for k in range(N):
        T=arb(k)/10
        for a in range(11):
            for b in range(a,11):
                if a==10:continue
                l=arb(fine[a+1])/40
                val=l.exp()
                if b<10 and k:
                    h=arb(fine[b+1])/40
                    val=val*normal((h-l)/T-T/2)+h.exp()*normal((l-h)/T-T/2)
                common[k,a,b]=common[k,b,a]=min(8000000,upper(val/3))
    require(common.min()>=0 and common.max()<=8000000)
    with open(path,"ab")as f:common.astype('<i4').tofile(f)

def build(second=False):
    length=7 if second else 10
    options=["-DSECOND_GRID"] if second else []
    with TemporaryDirectory(dir=here)as tmp:
        path=Path(tmp)/"rates.bin"
        exe=Path(tmp)/"state.exe"
        run(["g++","-std=c++17","-O3","-ftrapv",*options,here/"state.cpp","-o",exe],check=True)
        prep(path,classes)
        augment(path)
        extra(path)
        out=run([exe,path],check=True,stdout=-1,text=True).stdout
    from io import StringIO
    z=np.loadtxt(StringIO(out),delimiter=',',dtype=np.int64)
    require(z.shape==(121*length**3,5) and z[:,4].min()>=1340000 and z[:,4].max()<=2500000)
    require(np.array_equal(z[:,:4],np.indices((121,length,length,length)).reshape(4,-1).T))
    tab=z[:,4].reshape((121,length,length,length))
    require(np.all(np.diff(tab,axis=0)<=0))
    print("PASS",len(z),"scores",tab.min(),tab.max())
    return tab

if __name__=="__main__":
    check(build(),"state")
