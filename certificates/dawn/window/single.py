"""One-sided iid residual threshold for one signal."""
from large import arb,rt,cdf,verify,upper
from middle import run
assert __debug__
def small():
    D=arb(274)/1000
    def call(m):
        a=arb(m).log()/(rt*D)
        return cdf(D/rt-a)-m*cdf(-D/rt-a)
    for n in range(2,20):
        slack=call(1)-n*call(2)-n*(n-1)*call(n)
        assert slack>0
        print('tiny',n,'gap',slack.str(13),flush=True)
    print('PASS D <= .274',flush=True)

if __name__=='__main__':
    small()
    run(274000,3500000,40,True)
    for n,m in [(2,9),(10,14),(15,17),(18,18)]:
        verify(n,m,3500000,6000000,min(n-1,6),64,True)
    for a,b,J,g in [(350,430,6,64),(430,450,7,128),(450,500,8,240),(500,600,6,100)]:
        verify(19,19,a*10000,b*10000,J,g,True)
    bound=19*upper(arb(6),19,True)
    assert bound<1
    print('PASS D >= 6',bound.str(12))
    print('PASS single n=2..19')
