"""Independent numerical cross-check of examples specified in the received note."""
from verify import terms,Q,joint,arb,require,ctx
ctx.prec=160
def inv(p):
    return (p*2).erfcinv()*arb(2).sqrt()
def seven(q):
    a,b=arb(9)/20,arb(1)/6
    h=q/7
    z=[None]+[inv(h*i) for i in range(1,8)]
    r=a*b-((1-a*a)*(1-b*b)).sqrt()
    value=q+joint(z[2],0,-b)/2-joint(z[1],0,-b)-joint(z[2],0,-a)/3
    for rho,L in zip((a,b),terms):
        value+=sum(w*joint(z[i],z[j],rho)/60 for i,j,w in L)
    error=5*Q(z[7]*(2/(1+r)).sqrt())/4
    return value,error

value,e=seven(arb('1e-7'))
require(abs(value*10**7-arb('1.0001870150385367'))+e*10**7<arb('1e-16'),value)
print('received example q=1e-7: FDR/q central', (value*10**7).str(21),'remainder <=',(e*10**7).str(6))
value,e=seven(arb('.05'))
require(abs(value-arb('.04601325'))+e<arb('1e-6'),value)
print('received example q=.05: FDR central',value.str(14),'remainder <=',e.str(6))
x,y=inv(arb('.05')),inv(arb('.025'))
cost=arb('.05')+joint(x,x,arb('-.2'))-2*joint(x,y,arb('-.2'))
require(arb('.05011935404')<cost<arb('.05011935405'),cost)
print('received four-null value',cost.str(17))
print('PASS')
