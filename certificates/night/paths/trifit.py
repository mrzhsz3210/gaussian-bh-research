from triprice import inputs,maximum,check,cost,np
from scipy.optimize import linprog
from anti import B
from pathlib import Path
import json
def fit(p,cases):
    P=inputs()[0]
    s=np.maximum(P[:,0]/180,P[:,1]/60)
    basis=P/(s*60)[:,None]
    rhs=maximum(*p)/(24*60*s)
    obj=np.r_[3.,1.,np.zeros(35),3,3]
    bounds=[(-6,6)]*2+([(-15,0)]*11+[(-15,15)])*2+[(-10,10)]*11+[(None,None)]*2
    use=np.arange(0,len(rhs),300)
    result=[]
    for l,h,q,r in cases:
        expected=[]
        for j,G in enumerate(((l,h),(q,r))):
            for t in G:
                row=np.zeros(39)
                row[2+j*12:14+j*12]=B(t/20)
                row[37+j]=-1
                expected.append(row)
        for _ in range(100):
            a=linprog(obj,A_ub=np.vstack([expected,np.c_[-basis[use],np.zeros((len(use),2))]]),b_ub=np.r_[np.zeros(4),-rhs[use]],bounds=bounds)
            assert a.success
            err=rhs-basis@a.x[:37]
            if err.max()<1e-7:break
            use=np.unique(np.r_[use,err.argsort()[-24:]])
        z=check(p,[round(x*10**6)for x in a.x[:37]],True)
        result.append(z)
    return result
plans=[(a,b,u)for u in [0,4,8]for a,b in [(8,12),(6,12),(9,12),(0,12),(8,9),(9,9),(10,12),(10,10),(12,12),(8,0),(9,6),(6,9)]]
regions=[(30,44,44,1000),(30,44,55,1000),(30,44,70,1000),(30,44,90,1000),
         (30,44,44,55),(30,44,55,70),(30,44,70,90),(30,55,44,1000),(30,55,55,1000),
         (30,37,44,1000),(37,44,44,1000),(30,37,55,1000),(37,44,55,1000)]
def train(plans,regions,name):
    proof=[]
    for p in plans:
        fields=fit(p,regions)
        proof.append(fields)
        print(p,[cost(z,*r)for z,r in zip(fields,regions)],flush=True)
    Path(name+'.json').write_text(json.dumps(dict(plans=plans,rows=[[*r,list(z)]for r,z in zip(regions,zip(*proof))]),separators=(',',':')),encoding='ascii')
    with open(name+'.txt','w')as f:
        print(len(plans),file=f)
        for p in plans:print(*p,file=f)
        for r,z in zip(regions,zip(*proof)):
            print(*r,*(cost(v,*r)for v in z),file=f)
if __name__=='__main__':train(plans,regions,'tri_try')

