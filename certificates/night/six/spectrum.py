from verify import here,scale,write,run,TemporaryDirectory,Path,setup,c,mu
from tables import require,make,N,M,gate2,D,cuts,arb,upper
from independent import order
from scan import pair,bounds
from mixed import cap_table
from io import StringIO
import numpy as np

def data(cuts2,path,t):
    out,A,F,C=t
    groups=len(cuts2)+1
    second=[gate2(A,k)for k in cuts2]
    P=np.stack([A]+[q[:,1]for q,_ in second],axis=1)
    L=np.stack([v[0]for _,v in second]+[np.full(N,scale//2,dtype=np.int64)])
    H=out[:4].copy()
    H[2]=out[7]
    for k in [0,1,3]:
        for g in range(M):
            for i in range(N):
                c=arb(0)if g==0 else D(arb(min(N-1,i+1))/20,arb(cuts[g])/40-(arb(3)/4).log())
                if i==N-1:c=arb(0)
                H[k,g,i]+=upper((1-c)/2)
    R=P[:4].copy()
    for j in range(1,4):
        for k,u in enumerate(cuts2):
            for i in range(N):
                r=arb(j)/8
                R[j,k,i]+=upper(r*(D(arb(i)/20,arb(u)-(2*r).log())-1))
    with open(path,'ab')as f:
        for a in [P,L,H,R]:
            require(a.min()>-scale and a.max()<3*scale)
            a.astype('<i4').tofile(f)

def build():
    require(bounds[5:]==(44,55,70,90))
    setup(4,0)(4,mu,{2:c})
    with TemporaryDirectory(dir=here) as tmp:
        path=Path(tmp)/"rates.bin"
        exe=Path(tmp)/"check4.exe"
        run(["g++","-std=c++17","-O3","-ftrapv",here/"spectrum.cpp","-o",exe],check=True)
        tables=make()
        write(path,tables)
        with open(path,"ab")as f:
            tab=np.array(cap_table(1,N-1)[0],np.int64)
            require(tab.min()>=0 and tab.max()<scale)
            tab.astype('<i4').tofile(f)
        for v in [[5,8],[7,10],[9,13],[12,17]]:data(v,path,tables)
        txt=run([exe,path],check=True,stdout=-1,text=True).stdout
    z=np.loadtxt(StringIO(txt),delimiter=',',dtype=np.int64)
    require(z.shape==(4096,7))
    require(np.array_equal(z[:,:6],np.indices((4,)*6).reshape(6,-1).T))
    require(z[:,6].min()>=1845000 and z[:,6].max()<4*scale)
    return z[:,6].reshape((4,)*6)

def check(table):
    r=np.loadtxt(here/"uncleared.csv",delimiter=",",dtype=np.int64,skiprows=1)
    t=r[r[:,0]>=5]
    require(len(t)==204 and t.min()>=5)
    p=t[:,order]-5
    q=p[:,:,[0,1,3,2,4,5]].reshape(-1,6)
    peak=table[tuple(q.T)].reshape(len(t),-1).max(1)
    edge=np.array(pair(c),dtype=np.int64)[t].sum(1)
    a,b=mu.numerator,mu.denominator
    gap=4*(b-a)*scale+3*a*(peak-2*scale)+3*b*edge
    print("PASS 4096 bounds",peak.min(),peak.max(),"excluded",sum(gap<0),
          "largest upper margin",gap[gap<0].max(),"/",3*b*scale)
    left=np.vstack([r[r[:,0]<5],t[gap>=0]])
    content="12,13,14,23,24,34\n"+"".join(",".join(map(str,z))+"\n"for z in left)
    path=here/"residual.csv"
    if path.exists():require(path.read_text(encoding="ascii")==content)
    else:path.write_text(content,encoding="ascii")
    print("remaining",len(left),np.bincount(left[:,0]))

if __name__=="__main__":
    check(build())
