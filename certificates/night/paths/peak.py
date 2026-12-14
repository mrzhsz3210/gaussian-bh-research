from chord import *
from capcurve import L
def peaks():
    # log m = k/40, -320<=k<=320
    # s=z/10 along common axis. D difference on [s,s+.1]
    # use grid 1/200 in m, s endpoints and interior stationarity
    ulist=[arb(k)/200 for k in range(-1600,1601)]
    lu=[arb(k).log()for k in (1,2,3)]
    def vec(s,u):
        ps=[D(s,u-v)for v in lu]
        return [ps[0]-ps[1],ps[1]-ps[2]]
    hs=[[vec(arb(z)/10,u) for u in ulist]for z in range(41)]
    f=np.zeros((40,642),np.int64)
    for z in range(40):
        a=arb(z)/10
        b=arb(z+1)/10
        val=[]
        for k,u in enumerate(ulist):
            pair=[]
            for j in range(2):
                # maximum occurs at one of the endpoints or at stationary s^2=2u−log(j+1)−log(j+2)
                m=max(upper(hs[z][k][j]),upper(hs[z+1][k][j]))
                c=2*u-lu[j]-lu[j+1]
                if not(c<a*a or c>b*b):
                    require(c>0)
                    m=max(m,upper(vec(c.sqrt(),u)[j]))
                pair.append(m)
            val.append(pair)
        A=np.array(val,dtype=np.int64)
        # h_12 and h_23 are 1-Lipschitz in log m. At most 1/400 each.
        A[:,0]=np.maximum.accumulate(np.maximum(upper(arb(-8).exp()/2),A[:,0]))
        S=A.sum(1)+5000
        f[z,0]=upper(arb(-8).exp())
        f[z,1:-1]=np.maximum(S[:-1],S[1:]).reshape(640,-1).max(1)
        # m>8: h23 bounded by both its peak and the normal tail at s=b.
        tail=upper(normal((arb(3).log()-8)/b+b/2)/3)
        f[z,-1]=500000+tail
    require(f.min()>0 and f.max()<scale)
    return f
if __name__=='__main__':
    peaks().astype('<i4').tofile('peak.bin')
    print('PASS conditional peaks')

