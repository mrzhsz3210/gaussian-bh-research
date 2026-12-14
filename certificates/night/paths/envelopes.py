from anti import *
import sys,json,time
from pathlib import Path

def secondary(m,p,G,g0):
    # variables 0..48 trajectory prices, 49..51 three expected upper bounds
    obj=np.r_[2.,2.,np.zeros(47),1,1,4]
    bounds=[(-6,6)]*2+([(-15,0)]*11+[(-15,15)])*3+[(-10,10)]*11+[(None,None)]+[(0,None)]*2
    expected=np.zeros((4,52))
    for k,(j,d) in enumerate([(0,G[0]),(0,G[1]),(1,g0),(2,g0)]):
        expected[k,2+j*12:14+j*12]=B(d)
        expected[k,49+j]=-1
    use=m.copy()
    P=setup()[3]
    for n in range(300):
        a=linprog(obj,A_ub=np.vstack([expected,np.c_[-P[use],np.zeros((len(use),3))]]),
            b_ub=np.r_[np.zeros(4),-p[use]],bounds=bounds,options={'time_limit':4})
        if not a.success:raise ArithmeticError(a.message)
        err=p-P@a.x[:49]
        if err.max()<1e-7:return a.fun,a.x[:49],use
        use=np.unique(np.r_[use,err.argsort()[-22:]])
    raise ArithmeticError
def run():
    t=time.time()
    for r in range(5):
        w=r/4
        p=fit((w,0,1))
        m=np.r_[np.arange(0,len(p),400),np.arange(len(p)-20,len(p))]
        data=[]
        for D in [90,70,55]:
            out=[]
            for l,u in [(12,16),(16,20),(20,25),(25,30),(30,35),(35,40),(40,45),(45,50)]:
                y,x,m=secondary(m,p,(l/20,u/20),D/20)
                out.append(y)
                data.append([D,l,u,float(y),x.tolist()])
            print('LP',w,D,np.round(out,4),round(time.time()-t,2),flush=True)
        Path(f'profile{r}.json').write_text(json.dumps(data))
if __name__=='__main__':run()

