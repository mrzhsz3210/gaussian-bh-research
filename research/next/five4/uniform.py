"""Four equicorrelated true coordinates at rho=3/5, arbitrary alternative."""
from itertools import combinations_with_replacement,product
from flint import arb,fmpq
from obstruction import z
from triple import triple


coeff=[96,180,168,168,168,156,180,372,384,384,384,192,480,480,480,240,480,480,
       240,480,240,60,180,264,264,264,180,504,384,384,348,192,192,96,192,96,
       60,300,240,240,540,72,0,96,0,0,180,36,0,408,0,0,96,0,0,0]


def verify():
    bins=range(1,7)
    rows=list(combinations_with_replacement(bins,3))
    if len(rows)!=len(coeff):raise ArithmeticError('coefficient count')
    for b in combinations_with_replacement(bins,4):
        group=sum(w*b.count(i)*(b.count(j)-(i==j))*(b.count(k)-(i==k)-(j==k))
                  for w,(i,j,k) in zip(coeff,rows))
        for alt in bins:
            p=sorted([alt,*b])
            r=max([0]+[i for i,x in enumerate(p,1) if x<=i])
            charge=fmpq(group,24*60)+fmpq((b.count(2)-b.count(1))*(alt<=2),10)
            if charge<fmpq(sum(x<=r for x in b),max(1,r)):
                raise ArithmeticError((b,alt))
    base=arb(0)
    for w,cell in zip(coeff,rows):
        for e in product((0,1),repeat=3):
            idx=sorted(x-y for x,y in zip(cell,e))
            base+=w*(-1)**sum(e)*triple(*idx)
    base/=60
    phi=lambda x:(-x*x/2).exp()/(2*arb.pi()).sqrt()
    D=100*(2*phi(z[1])-phi(z[2]))
    def g(x):
        return (D*x/(2*(2*(1-x*x)).sqrt())).erf()
    mesh=[arb(j)/100000 for j in (89500,92000,94000,96000,97500,98500,
                                   99000,99500,99800,99950,99995,100000)]
    if not (D>0 and mesh[0]>arb(3)/5 and mesh[-1]==1):raise ArithmeticError(mesh)
    peak=4*g(mesh[0])
    for l,u in zip(mesh,mesh[1:]):
        if not l<u:raise ArithmeticError((l,u))
        v=arb(3)/5*l+arb(4)/5*(1-l*l).sqrt()
        top=arb(1) if u==1 else g(u)
        peak=peak.max(top+3*g(v))
    if not base+peak/1000<arb('.04995'):raise ArithmeticError((base,peak))
    print('PASS, 756 pointwise inequalities')
    print('triple contribution',base.str(16))
    print('switch cost bound',(peak/1000).str(16))
    print('total upper bound',(base+peak/1000).str(16))


if __name__=='__main__':
    verify()
