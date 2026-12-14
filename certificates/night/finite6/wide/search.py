from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import design, split
from design import setup,levels,index,np
design.SCALE=24000

def ticks(a):return np.rint(120000*np.array(a)).astype(int)
def generate(data,cut):
    tri=[];gate=[]
    total=144288
    def expand(p,knots,lower):
        y=np.rint(index(np.arange(33),knots)@p).astype(int)
        y[:lower]=0
        return y
    for l,r in [(0,.02),(.02,.03)]:
        c,p,k,n,U,V=design.solve(data,cut,l,r)
        P=expand(p,n,cut)
        gap=total-U.max()-V.max()
        tri.append([*c[:84],*P,int(U.max()+gap*.50)])
        gate.append([*ticks((l,r)),*c[84:],*P,*([0]*33),k,int(V.max()+gap*.49)])
    for a,b in [(0,.02),(.02,1)]:
        c,target,knots,alt=split.solve(data,cut,.03,1,a,b)
        d=len(knots)
        C,W2,W3,P2,P3,Q=np.split(c[:-5],[84,112,140,140+d,140+2*d])
        k2,k3=c[-5:-3]
        P2=expand(P2,knots,cut);P3=expand(P3,knots,cut);Q=expand(Q,alt,0)
        gap=total-sum(target)
        u,v,w=np.floor(target+gap*np.array([.36,.34,.29])).astype(int)
        tri.append([*C,*(P2+P3),u])
        gate.append([*ticks((.03,1)),*W2,*P2,*Q,k2,v])
        gate.append([*ticks((a,b)),*W3,*P3,*(-Q),k3,w])
    return tri,gate

def upper(data,cut):
    g,T,H,Z,lev=data
    end=np.array([114000,115000,116000,116500,117000,117400,117750,118000,
                  118250,118500,118750,119000,119250,119500,119750,120000])
    H=H[H[:,0]>=cut]
    Z=design.gate_table(H,end/120000)
    c,p,k,n,U,V=design.solve((g,T,H,Z,end),cut,114000,120000)
    P=np.rint(index(np.arange(33),n)@p).astype(int)
    P[:cut]=0
    gap=144288-U.max()-V.max()
    return ([*c[:84],*P,int(U.max()+gap*.52)],
            [114000,120000,*c[84:],*P,*([0]*33),k,int(V.max()+gap*.47)])

if __name__=='__main__':
    data=setup(32,4,levels)
    tri,gate=generate(data,5)
    t,g=upper(data,5)
    tri.append(t)
    gate.append(g)
    gate[2][1]=gate[4][1]=gate[5][1]=114000
    gate[3][1]=gate[5][0]=2450
    for name,rows in [('triple',tri),('gate',gate)]:
        trial=str(len(rows))+' 5\n'+''.join(' '.join(map(str,row))+'\n' for row in rows)
        path=Path('candidate_'+name+'.txt')
        path.write_text(trial)
        print(path,'matches input',trial==Path('inputs/'+name+'.txt').read_text())
