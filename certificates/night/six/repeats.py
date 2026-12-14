"""Reproduce the projected bounds for one repeated group and the residual grid."""
from verify import here,root,Q,setup,require,make,scale,run,TemporaryDirectory,Path,write
from tables import cuts,D,arb,upper,N,M,layer
from mixed import cap_table,rows
from triple import copies,fourth
from scan import pair,bounds,edges
from collections import Counter
from io import StringIO
import csv

import numpy as np

def write_more(path):
    write(path,make())
    with open(path,"ab") as f:
        def emit(v):
            require(v.min()>=0 and v.max()<2*scale)
            v.astype('<i4').tofile(f)
        for m in (1,2,3):
            a=np.empty((2,M,N),np.int64)
            for j,u in enumerate(cuts[1:]):
                for i in range(N):
                    s=arb(i)/20
                    for k in range(2):
                        x=D(s,arb(u)/40-arb(m+k).log()) if j+1<M else arb(1)
                        a[k,j,i]=upper(x*m/(m+1+k))
            emit(a)
            emit(np.array(cap_table(m,N-1)[0],np.int64))
        for m in (2,3):
            for j in range(2):
                emit(m*layer(m+j,m+j+1))

def rebuild():
    require(bounds==(0,6,12,20,30,44,55,70,90))
    a,b,c=rows[Q(1)]
    setup(4,0,copies="mixed")(2,Q(1),{2:a,0:b,1:c})
    setup(4,0,copies="triple")(3,Q(1),{2:copies,1:fourth})
    with TemporaryDirectory(dir=here) as tmp:
        path=Path(tmp)/'tables.bin'
        exe=Path(tmp)/'check.exe'
        run(["g++","-std=c++17","-O3","-ftrapv",here/"front.cpp","-o",exe],check=True)
        write_more(path)
        result=[]
        for m in (2,3):
            data=run([exe,path,str(m)],check=True,stdout=-1,text=True).stdout
            table={}
            for row in csv.reader(StringIO(data)):
                a,b,c,w=map(int,row)
                table[a,b,c]=table[b,a,c]=w
            need={(i,j,k) for i in range(9) for j in range(9) for k in range(9)
                  if m==2 or (i==j and not k)}
            require(set(table)==need)
            if m==2:
                expected=(here/"duo_bounds.csv").read_text(encoding="ascii")
                require(data==expected)
            result.append(table)
            print("PASS multiplicity",m,"entries",len(table),"range",min(table.values()),max(table.values()))
    return result

def check(u,v):
    old=root/"advance/critical/open.csv"
    with old.open(encoding="ascii") as f:
        grid=[tuple(map(int,row[:6])) for row in list(csv.reader(f))[1:]]
    require(len(set(grid))==len(grid)==2852)
    idx={e:i for i,e in enumerate(edges)}
    idx.update({(j,i):k for k,(i,j) in enumerate(edges)})
    a,b,c=map(pair,rows[Q(1)])
    p,q=map(pair,[copies,fourth])
    def margin(t):
        def d(i,j):return t[idx[i,j]]
        def two(i,j):
            k,l=edges[5-idx[i,j]]
            cost=a[d(i,j)]+b[d(k,l)]+sum(c[d(e,f)]for e in (i,j)for f in (k,l))
            cap=sum(u[d(e,k),d(e,l),d(k,l)]for e in (i,j))
            return 3*cap+6*cost-2*scale
        def three(j):
            cost=sum((q if j in e else p)[t[h]]for h,e in enumerate(edges))
            cap=sum(v[d(e,j),d(e,j),0]for e in range(4)if e!=j)
            return 2*cap+6*cost+9*scale
        return min(two(*e)for e in edges),min(three(j)for j in range(4))
    counts=Counter()
    remaining=['12,13,14,23,24,34']
    worst=-100*scale
    for t in grid:
        x,y=margin(t)
        if min(t)>=6:
            counts["separated"]+=1
        elif min(x,y)<0:
            counts["double" if x<0 else "triple"]+=1
            worst=max(worst,min(x,y))
        else:
            counts["open"]+=1
            remaining.append(','.join(map(str,t)))
    print("grid",len(grid),dict(counts),"worst repeated upper margin",worst,"/",6*scale)
    data="\n".join(remaining)+"\n"
    path=here/"remaining.csv"
    if path.exists():require(path.read_text(encoding="ascii")==data)
    else:path.write_text(data,encoding="ascii")
    print("PASS remaining.csv")

if __name__=="__main__":
    check(*rebuild())


