"""Cut values are multiples of 1/120000. Enforce every price kink."""
from bisect import bisect_right

wide_add={
    'CC':[[117950,118050],[118975,119025]],
    'AB':[[995,1005],[1995,2005],[],[]],
    'AC':[[995,1005,2150,2250,2350,118650,118750,119875,119925],
          [1550,1650,1995,2005,2350],[116980,117020],
          [116625,116875,116980,117020,117125,117300,117350,117400,117450,117550,117600]],
    'BC':[[],[],[118975,119025],[113875,114125,116980,117020,118975,119025]]
}

def basegrid():
    return set([4,10,50,100,200,300,400,500,600,700,800,900,950,975,1000,1025,1050,1100,
        *range(1200,6001,100),1950,1980,2020,2050,2950,3050,
        *range(6200,10001,200),*range(10500,15001,500),*range(16000,30001,1000),
        *range(32000,100001,2000),*range(101000,110001,1000),*range(110500,115001,500),
        *range(115250,118001,250),*range(118100,119901,100),119950,119990,119996])

def levelgrid(p,i,j):
    g=p['gates'][i]
    lo,hi=g['bounds']
    nodes=basegrid()
    if j is None:
        if p['name']in wide_add:nodes.update(wide_add[p['name']][i])
    else:
        nodes.update(p['cuts'])
        if j in (0,1):
            nodes.update([116875,116950,116980,116995,117005,117020,117050,117125,
                          117875,117950,117980,117995,118005,118020,118050])
        if j==0 and p['name']=='BC' and i==3:nodes.update([5950,5980,6020,6050])
        if j==1:nodes.update([115975,116025,118975,119025])
    seq=sorted(k for k in nodes if max(lo,4)<=k<=min(hi,119996))
    assert seq[0]==max(lo,4) and seq[-1]==min(hi,119996)
    assert not lo<24000<hi or 24000 in seq
    return seq

def transfer(k,c,H):
    j=min(len(c)-2,bisect_right(c,k)-1)
    den=c[j+1]-c[j]
    v=(4*((c[j+1]-k)*H[j]+(k-c[j])*H[j+1])+den-1)//den
    if k in (4,119996):v=max(v,4*H[0 if k==4 else -1])
    return v
