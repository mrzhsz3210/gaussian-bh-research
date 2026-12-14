"""Float candidate generation. No correctness decisions."""
from itertools import combinations_with_replacement as comb
from pathlib import Path
from scipy.optimize import linprog
from scipy.linalg import block_diag
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from find import np,act,pass0,bins,table,stats,diff,grouped
from fit import singles
from probe import off

idx,prices=grouped()
D=np.array([np.eye(6)[list(a)].mean(0) for a in comb(range(6),3) for _ in range(6)])
E=np.tile(np.eye(6),(len(idx)//6,1))
SCALE=24000
def sample():
    n=64
    g=np.array([(i,j,k) for i,j,k in comb(range(n+1),3) if k<=i+j and i+j+k<=2*n and i<=10])
    p=np.arange(1,6)/100
    F=np.concatenate([stats(table(t/n,[p,p,p],n=48)) for t in np.array_split(g,6)])
    cs=np.unique(np.r_[np.arange(0,100001,1000),np.arange(100000,200001,5000),np.arange(200000,900001,20000),np.arange(900000,1000001,1000)])
    V=singles(128,p,cs[1:-1]/10**6)
    return [F[g[:,2]<=10],F[g[:,1]>=6]],cs,V

def solution(data,l,r,eps):
    source,cs,V=data
    Q=V[:,(cs>=l)&(cs<=r)].reshape(-1,6)
    reg=source+[Q,Q]
    obj=np.r_[act[idx],off[idx]]
    A=np.c_[np.tile(prices,(2,1)),np.kron(np.array([[0],[1]]),np.c_[D,E])]
    Y=block_diag(*reg)
    W=-np.repeat(np.eye(4),[len(u) for u in reg],axis=0)
    Z=np.vstack((np.c_[-A,np.zeros((len(A),4))],np.c_[100*Y,W]))
    m=np.c_[block_diag(diff,diff),np.zeros((2*len(diff),16))]
    H=np.vstack((np.c_[Z,np.zeros((len(Z),len(m)))],np.c_[m,-np.eye(len(m))],np.c_[-m,-np.eye(len(m))]))
    b=np.r_[-obj,np.zeros(len(H)-len(obj))]
    bounds=([(-3,3)]*55+[(0,0)])*2+[(-3,3)]*12+[(None,None)]*4+[(0,None)]*len(m)
    sol=linprog(np.r_[np.zeros(A.shape[1]),np.ones(4),np.full(len(m),eps)],A_ub=H,b_ub=b,bounds=bounds)
    if not sol.success:raise ValueError(sol.message)
    c=np.ceil(SCALE*sol.x[:124]-1e-7).astype(np.int64)
    y=[c[:56],c[56:112],c[112:118],c[118:]]
    z=np.array([100*(f@v).max() for f,v in zip(reg,y)])
    slack=5*SCALE-z.sum()
    print(l,r,'value',z.sum()/SCALE,'parts',np.round(z,1),'gap',round(slack),'norms',np.round(np.abs(diff@c[:56]).sum()/SCALE,2),np.round(np.abs(diff@c[56:112]).sum()/SCALE,2),flush=True)
    s=np.floor(z+slack*np.array([.20,.64,.075,.075])).astype(np.int64)
    return [[*y[0],0,s[0]],[*y[1],0,s[1]],[l,r,*y[2],0,0,s[2]],[l,r,*y[3],0,0,s[3]]]

def main():
    data=sample()
    cuts=[0,28000,36000,48000,65000,1000000]
    rows=[solution(data,l,r,.00006) for l,r in zip(cuts,cuts[1:])]
    for name,array in zip(['tight','cross','inside','outside'],zip(*rows)):
        Path(name+'.txt').write_text(str(len(array))+'\n'+''.join(' '.join(map(str,row))+'\n' for row in array),encoding='utf8')
if __name__=='__main__':main()


