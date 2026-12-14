from proof import *
PI=arb.pi()
ROOT=(2*PI).sqrt()
E=arb(1).exp()
@lru_cache(None)
def path(u,v,n=8):
    y=[z(arb((n-j)*u+j*v)/(n*DEN)) for j in range(n+1)]
    dt=arb(v-u)/DEN
    out=[]
    for p,r in zip(y,y[1:]):
        x=p.union(r)
        sq=x.abs_lower()**2
        vel=dt*ROOT*((sq.union(x.abs_upper()**2))/2).exp() if u!=v else arb(0)
        out.append((x,vel,sq))
    return out
@lru_cache(None)
def cap(k):
    if k==32:return None
    return (PI*k/64).tan()
@lru_cache(None)
def gap(a,b,k):
    al=a[0]+b[0]-DEN;ar=a[1]+b[1]-DEN
    if (not al and not ar) or (a[0]==a[1] and b[0]==b[1]):return arb(0)
    bound=cap(k)
    mx,gmax=arb(0),arb(0)
    for (p,v,s),(r,w,t) in zip(path(*a),path(*b)):
        g=(-(s+t)/4).exp()*(v+w).abs_upper()**2
        h=(p+r).abs_lower()
        if bound is not None:
            g*=(-(p-r).abs_lower()**2/(8*bound**2)).exp()
        g=g.upper()
        gmax=gmax.max(g)
        if al*ar<=0:continue
        h=h.max(ROOT*min(abs(al),abs(ar))/DEN)
        H=2/(h*E.sqrt())
        if bound is not None:H=H.min(bound)
        mx=mx.max(g*H)
    if al*ar>0:return (mx/(32*PI)).upper()
    val=gmax*DEN/(8*PI*abs(al-ar))
    if bound is not None:val=val.min(gmax*bound/(32*PI))
    if not al or not ar:
        val=val.min(gmax*DEN/(2*PI*ROOT*E.sqrt()*E*abs(al-ar)))
    return val.upper()

def charge(c,m,dom):
    d=len(m[1])+1
    C=shape(c,d)
    a,b,x,y=dom
    ans=arb(0)
    for e,f,h,lo,up in [(0,1,2,x,32),(1,2,0,x,32),(2,0,1,a,b)]:
        for i,u in enumerate(m[e]):
            for j,v in enumerate(m[f]):
                def at(s,t):
                    q=[0,0,0]
                    q[e]=i+s;q[f]=j+t;q[h]=k
                    return C[tuple(q)]
                low=high=0
                for k in range(len(m[h])+1):
                    w=at(0,0)+at(1,1)-at(0,1)-at(1,0)
                    low=min(low,w);high=max(high,w)
                if low:ans-=low*gap(u,v,up)
                if high:ans+=high*gap(u,(DEN-v[0],DEN-v[1]),32-lo)
    return ans.upper()

def charges(data,row):
    t=tuple((2*i*data['q'][0],2*i*data['q'][1]) for i in range(1,6))
    k,l=data['knots']
    u=tuple((k[i],l[i])for i in interval(row,k)[1:-1])
    dom=domain(row['mode'],data['cut'])
    return [charge(c,(t,t if j<len(dom)//2 else u,t),d) for j,(c,d) in enumerate(zip(row['coeff'],dom))]
def floor5(data):
    l,u=data['q']
    r=data['rho']
    if r==-10000:
        require(l>=500000,'line')
        cost=arb(0)
    else:
        t=arb(r)/10000
        x=z(arb(l)/UNIT).union(z(arb(u)/UNIT)).abs_lower()
        cost=((1-t)/(1+t)).sqrt()*(t*x*x/(1+t)).exp()*(arb(u-l)/UNIT)**2/4
    return [(two(q,r)-cost)*5*UNIT/q for q in (l,u)]
def continuum(data):
    levels=floor5(data)
    margins=[]
    for i,row in enumerate(data['rows']):
        loss=sum(charges(data,row))
        for q,lower,g in zip(data['q'],levels,row['goals']):
            margin=lower-(sum(g)+loss*5*UNIT/q)/data['S']
            require(margin>0,(i,q,margin))
            margins.append(margin)
    print('PASS interval',data['q'],'min margin >',min(lower_bound for lower_bound in map(lambda v:v.lower(),margins)).str(10),flush=True)

