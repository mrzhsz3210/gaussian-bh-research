"""Exact comparison of all box states. Arb compares against the all-null example."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from join import Q,ordered,combinations,check,read,norm
from flint import arb,acb,ctx

def verify():
    cut,tri=read('inputs/triple.txt')
    other,gates=read('inputs/gate.txt')
    check(cut==other==5 and len(tri)==5 and len(gates)==7)
    layout=[(0,2400),(2400,3600),(3600,114000),(0,2450),(3600,114000),(2450,114000),(114000,120000)]
    check([tuple(v[:2]) for v in gates]==layout)
    check(all(len(v)==98 and max(map(abs,v))<=150000 and v[-2]>=0 for v in gates))
    upper=Q(0)
    count=0
    for j,(u,rows) in enumerate(zip(tri,((0,),(1,),(2,3),(4,5),(6,))),1):
        check(len(u)==118 and u[83]==0 and max(map(abs,u))<=150000)
        check([sum(gates[r][i] for r in rows) for i in range(30,96)]==u[84:-1]+[0]*33)
        triple=dict(zip(ordered(range(7),3),u[:84]))
        scores=[dict(zip(ordered(range(7),2),gates[r][2:30])) for r in rows]
        size=norm(triple)
        check(size<10**7)
        for bins in ordered(range(7),5):
            a=sum(triple[x] for x in combinations(bins,3))
            b=[sum(score[x] for x in combinations(bins,2)) for score in scores]
            for alt in range(7):
                k=max([0]+[r for r,v in enumerate(sorted((*bins,alt)),1) if v<r])
                true=sum(v<k for v in bins)
                price=a+sum(v for r,v in enumerate(b,2) if alt>=r)
                check(10*24000*true<=max(1,k)*price)
                count+=1
        bound=Q(u[-1]+sum(gates[r][-1] for r in rows),120*24000)
        upper=max(upper,bound)
        print(j,'gate rows',*[r+1 for r in rows],'mixed norm',size,'upper',bound)
    check(count==16170 and upper<Q(501,10000))
    print('PASS',count,'cases, max central bound',upper)
    return upper

def real(q):
    return arb(q.numerator)/q.denominator

def example(level):
    q=real(level)
    a,b=((2*t).erfcinv()*arb(2).sqrt() for t in (q/2,q))
    def joint(x,y):
        def f(r,analytic):
            d=1-r*r
            return (-(x*x+y*y-2*r*x*y)/(2*d)).exp()/d.sqrt(analytic=analytic)
        return acb.integral(f,0,-arb(1)/5).real/(2*arb.pi())
    return q+joint(b,b)-2*joint(a,b)

def compare(upper):
    ctx.prec=112
    mid=Q(1,20)
    for left,right,slope in ((Q(4999,100000),mid,1),(mid,Q(50002,1000000),Q(25,3))):
        u=upper+slope*(right-left)
        v=example(left)
        check(real(u)<v)
        print('PASS',left,right,'mixed <',u,'all-null >=',v.str(20))

if __name__=='__main__':
    compare(verify())
