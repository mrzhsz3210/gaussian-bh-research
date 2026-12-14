"""K=6: both alternatives are assigned and all truths fit in two close pairs."""
from chamber import F, setup, g, require, ball
from one4 import coeff

inside = coeff("-519/500 0 0 0 0 -32/125 0 0 0 -16/125 -461/1000 8627/30000")
outside = coeff("0 0 0 0 -19/500 -69/125 -48/125 -36/125 -153/1000 0 0 507113/780000")
close = coeff("0 0 0 0 -479/1000 -208/1000 -988/1000 -447/1000 0 0 -379/1000 0")
close[F(1)] = -F(5,3) - sum(t*z for t,z in close.items())
remote = coeff("0 0 0 0 -797/1000 -181/1000 -393/1000 0 0 -408/1000 0 1559/1000")


def distances():
    for c in (inside,outside,close,remote):
        print("g endpoints",g(c,0).str(10),g(c,F(3,5)).str(10),g(c,3).str(10))
    require(sum(t*z for t,z in close.items()) == -F(5,3), "close origin")
    require(g(close,F(3,5)) < -ball(F(5,3)) and g(remote,3)<0, "close endpoint")
    n = 50
    h = 3*n//5
    near = [g(inside,F(i,n)) for i in range(h+1)]
    far = [g(outside,3+F(i,n)).max(g(outside,0)) for i in range(2*h+1)]
    peak = max(max(near[i:i+2])+max(near[j:j+2])+far[0]+far[i+1]+far[j+1]+far[i+j+2]
               for i in range(h) for j in range(h))
    require(peak < -ball(F(4,3)),peak)
    print("PASS overlap",peak.str(12))


if __name__ == "__main__":
    distances()
    setup(4,0)(2,F(0),{0:inside,1:outside,2:inside})
    setup(4,0,copies=2)(2,F(1,2),{0:close,1:remote,2:close})
