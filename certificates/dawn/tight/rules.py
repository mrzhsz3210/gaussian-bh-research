"""Parameter ranges for the upper certificate. Distances in percent,
gate cutpoints in tenths of one BH step. The final marker includes infinity."""
from cells import audit,SCALE

inf=1000000
def regions():
    def pair(a,b):
        return (2,1),{(0,0):(a,b),(0,1):(max(a,48-b),100)}
    return {'A':((2,1),{(0,0):(2,48),(0,1):(0,48)}),
            'B':((3,),{(0,0):(60,100)}),
            'C':pair(6,15),'D':pair(15,30),'E':pair(30,44),'G':pair(44,60),'F':pair(0,6)}

def domains(name):
    if name=='F':
        yield 1,0,15,0
        yield 1,15,23,0
        yield 1,23,30,0
        # t2 >= 3. Use D3 and a bound for the correction.
        for a,b,mu,pay in [(0,14,0,161),(14,17,230,58),(17,19,230,56),
                           (19,20,230,56),(20,21,210,57),(21,22,200,57),
                           (22,25,170,68),(25,40,0,161),(40,100,0,161),(100,inf,0,161)]:
            yield -mu,a,b,pay
    else:
        cuts=[0,inf] if name=='A' else [0,10,15,20,25,30,35,40,50,65,100,200,inf]
        if name=='B':cuts=[0,10,15,20,24,26,28,30,32,34,36,38,40,45,50,65,100,200,inf]
        for a,b in zip(cuts,cuts[1:]):
            yield 1,a,b,0

def extra(domain,left):
    g,a,b,pay=domain
    if g>=0 or left<30000:return pay
    if left>=40000:return {14:41,17:29,19:22,20:31,21:35,22:51}[a]
    return {14:50,17:39,19:33,20:41,21:44,22:60}[a]

def row(key,region,domain,left,right,cert):
    sz,rr=region
    g,a,b,pay=domain
    const,coef,count=audit(sz,g,cert)
    v=[key,left,right,a,b,const+extra(domain,left)*(SCALE//1000),len(rr),len(sz)]
    for e,rg in rr.items():
        v.extend(rg)
        for p in coef[e]:
            for i in range(5):
                for j in range(i,5):
                    v.append(0 if j==4 else p[4*i+j]+(p[4*j+i] if i<j else 0))
    for i,n in enumerate(cert[-1]):
        v.append(n)
        for p in coef[i,len(sz)]:
            v.extend(p+[0])
    return ' '.join(map(str,v)),count
