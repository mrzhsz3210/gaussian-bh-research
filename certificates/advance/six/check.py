"""Exact checks of the geometry and interpolation remainders.
Run radial.py to regenerate radial.txt before this file.
"""
from radial import *
from itertools import product
from pathlib import Path
from functools import lru_cache
def data():
    table=[list(map(int,line.split())) for line in Path('radial.txt').read_text(encoding='utf-8-sig').splitlines()]
    levels=list(range(10,100,10))+list(range(100,400,20))+list(range(400,4401,25))
    require([x[0] for x in table]==levels+[-1] and all(len(x)==13 for x in table[:-1]),'nodes')
    bounds=[]
    small=[]
    for group,B,g in CASES:
        b=Q(B,80)
        terms=[max(Q(0),min(Q(1,j+1),1-Q(2*group+3,2*(j+1)) if j<=group+1 else 1)-b/j)
               for j in range(2,6)]
        small.extend([ceilq(b+5*max(terms)+Q(1,50)*(1+g))]*2)
    bounds.append([0,10,*small])
    for prev,row in zip(table[:-2],table[1:-1]):
        lo,hi=prev[0],row[0]
        err=ceilq(Q(5*18*(hi-lo)**2,8*1000**2)*(Q(300,lo)+Q(1,4)))
        err=min(err,ceilq(Q(11*(hi-lo),8000)))
        bounds.append([lo,hi,*[max(a,b)+err for a,b in zip(prev[1:],row[1:])]])
    V=arb(22)/5
    big=[]
    for group,B,g in CASES:
        b=arb(B)/80
        for t in [1,2]:
            if group<2:
                r=group+2
                extra=5*(((arb(r)/(3-t)).log()/(V*(2*arb.pi()).sqrt()))+(1-C(arb(2*r+1)/(2*r),V))/(r+1))
            else:
                extra=arb(table[-1][t])/S+arb(5)/2*(1-C(arb(1)/4,V))
            big.append(upper(b+extra))
    bounds.append([4400,100000,*big])
    return np.array(bounds,np.int64)
def Phi(t):return (-t/sq2).erfc()/2
def overlap(s,d):
    if not d:return s
    v=arb(d)/1000
    return Phi(s.log()/v-v/2)+s*Phi(-s.log()/v-v/2)
@lru_cache(None)
def saving(d):
    return -upper(-(4*overlap(arb(1)/2,d)-2*overlap(arb(1),d)))
def near(B):
    # Cases 1 and 2 at distances <=1/4.
    prob=Phi(arb(1)/8-4*arb(2).log())
    for col in [4,6]:
        mask=B[:,1]>140
        worst=3*int(B[:,col+1].max())+2*int(B[mask,col].max())
        score=arb(worst)/(5*S)+prob
        print('near',col,score)
        require(score<1,'large radii')
    for col,mult in [(9,10),(13,9)]:
        group=B[:,col]
        short=sum(int(group[B[:,0]<d].max()) for d in (140,390))
        targets=[]
        for lo,hi,*_ in B:
            total=0
            for d in (140,390):
                if lo<4400:total+=min(saving(max(int(lo)-d,0)),saving(int(hi)+d))
            targets.append(total)
        others=24*group-mult*np.array(targets,np.int64)
        worst=Q(24*short+3*int(others.max()),120*S)
        print('near cross',col,float(worst),B[others.argmax(),:2])
        require(worst<1,'near')
prices=[14519,-20562,0,-1508,-339,0,-4172]
def chamber():
    unit=8**30
    grid=[5**j*8**(30-j) for j in range(31)]
    powers=[5**j*8**(6-j) for j in range(7)]
    for gaps in product(range(8),repeat=4):
        row=[unit]
        power=0
        for t in gaps:
            power+=t
            row.append(0 if t==7 or row[-1]==0 else grid[power])
        # Price terms, common denominator 100000*8^6.
        credit=sum(c*min(8**6*row[j],p*row[i]) for p,c in zip(powers,prices) if c for i in range(4) for j in range(i+1,5))
        for j,x in enumerate(row,1):
            charge=37500*(sum(row[:j])-j*x)+22500*sum(row[j:])
            require(credit+8**6*charge>=0,(gaps,j))
    print('chambers PASS')
def price(d):
    base=overlap(arb(1),d)
    return sum(c*(2*overlap((arb(5)/8)**i,d)-(arb(5)/8)**i*base) for i,c in enumerate(prices))/100000
def far(B):
    # Symmetric pairs. Coefficients in units of 10^-8.
    ds=np.array([*range(250,501,10),*range(520,8801,20)],np.int64)
    ys=np.array([upper(10*price(int(d))) for d in ds],np.int64)
    require(ys.max()<0,'price sign')
    dl,dh=ds[:-1,None],ds[1:,None]
    P=np.maximum(ys[:-1],ys[1:])[:,None]
    index=np.triu_indices(len(B)-1)
    i,j=index
    for col,alpha in [(11,5000000),(13,4100000)]:
        val=B[:,col]
        best=0
        for a in range(0,len(i),400):
            k,m=i[a:a+400],j[a:a+400]
            l,h=B[k,0],B[k,1]
            u,v=B[m,0],B[m,1]
            cos=np.full((len(dl),len(k)),-S,dtype=np.int64)
            for x in (l,h):
                for y in (u,v):
                    den=2*x*y
                    q=-((dl*dl-x*x-y*y)*S//np.maximum(1,den))
                    cos=np.maximum(cos,np.where(den==0,S,q))
            extra=P+(alpha*(np.minimum(cos,S)+S//4)+S-1)//S
            obj=val[k]+val[m]+2*extra
            obj[(dl>h+v)|(dh<u-h)]=0
            if obj.max()>best:
                best=int(obj.max())
                r,c=np.unravel_index(obj.argmax(),obj.shape)
                at=(l[c],u[c],dl[r,0])
        high=Q(int(val[-1]+val.max()),2*S)+Q(alpha,8*S)
        print('far',col,best/(2*S),at,float(high))
        require(best<2*S and high<1,'far')
def main():
    B=data()
    print('upper maxima',B[:,2:].max(axis=0)/S)
    print('tail',B[-1,2:]/S)
    require(B[:,3].max()<S,'case 0')
    chamber()
    near(B)
    far(B)
if __name__=='__main__':main()





