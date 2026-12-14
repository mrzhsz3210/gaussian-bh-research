"""Two-sided one-alternative bound. Run with Python and python-flint."""
from flint import arb,ctx

assert __debug__
ctx.prec = 96
root = arb(2).sqrt()
tail = lambda x: (x/root).erfc()/2


def verify(n=256):
    q = arb(1)/20
    z1,z2,z4 = [(1-j*q/4).erfinv()*root for j in (1,2,4)]
    peak = arb(0)
    for i in range(n):
        a,b = arb(i)/n,arb(i+1)/n
        upper = (1-a*a).sqrt()
        lower = (1-b*b).sqrt()
        # The upper and lower boundaries for the same regression residual.
        top, bottom = z2-a*z1, z4-b*z2
        if i==n-1:
            assert top<0
            shell = tail(-top/upper)
        else:
            assert (top<0 or top>=0) and (bottom<0 or bottom>=0)
            shell = (tail(-top/upper if top<0 else -top/lower)
                     -tail(-bottom/lower if bottom<0 else -bottom/upper)).max(0)
        peak = peak.max(shell/4 + arb(13)/12*tail(z4*((1+a)/(1-a)).sqrt()))
    print('maximum charge per peer',peak)
    assert peak < arb(31)/1000
    print('PASS mixed FDR/q <',arb(3)/4*(arb(5)/4+arb(62)/1000))


if __name__=='__main__':
    verify()

