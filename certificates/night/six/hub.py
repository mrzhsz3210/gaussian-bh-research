"""Joint profile of the center duplicate and three singletons."""
from radial import fine,classes,prep,augment,TemporaryDirectory,Path,run,here,arb,D,upper,normal,require,layer
from fineprice import check
from tables import N
from mixed import cap_table
import numpy as np

def extra(path):
    A=np.empty((2,11,N),np.int64)
    for m,u in enumerate(fine[1:]):
        for i in range(N):
            for j in range(2):
                x=D(arb(i)/20,arb(u)/40-arb(2+j).log()) if m<10 else arb(1)
                A[j,m,i]=upper(x*(arb(1)/3 if j==0 else arb(1)/2))
    common=np.full((N,11,11),333334,dtype=np.int64)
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
                common[k,a,b]=common[k,b,a]=min(333334,upper(val/6))
    with open(path,"ab")as f:
        for x in [A,np.array(cap_table(2,N-1)[0]),2*layer(2,3),2*layer(3,4),common]:
            require(x.min()>=0 and x.max()<2000000)
            x.astype('<i4').tofile(f)

def build():
    with TemporaryDirectory(dir=here)as tmp:
        path=Path(tmp)/"rates.bin"
        exe=Path(tmp)/"hub.exe"
        run(["g++","-std=c++17","-O3","-ftrapv",here/"hub.cpp","-o",exe],check=True)
        prep(path,classes)
        augment(path)
        extra(path)
        out=run([exe,path],check=True,stdout=-1,text=True).stdout
    from io import StringIO
    z=np.loadtxt(StringIO(out),delimiter=',',dtype=np.int64)
    require(z.shape==(117000,5) and z[:,4].min()>=1390000 and z[:,4].max()<=2500000)
    require(np.array_equal(z[:,:4],np.indices((117,10,10,10)).reshape(4,-1).T))
    tab=z[:,4].reshape((117,10,10,10))
    require(np.all(np.diff(tab,axis=0)<=0))
    print("PASS 117000 scores",tab.min(),tab.max())
    return tab

if __name__=="__main__":
    check(build(),"hub")
