"""Certificate for the 3+1 split in K=6 with one assigned alternative per cluster."""
from chamber import F, setup, g, require, ball, cdf

small = {1:F(-7,15)}
near = {F(1,5):F(-5,6), F(1,4):F(-2,3), F(1,2):F(-2,3), F(3,4):F(-4,3), 1:F(5,6)}
outer = {F(1,2):F(-2,15), F(3,5):F(-19,24), F(2,3):F(-1,80),
         F(3,4):F(-2,3), F(4,5):F(-1,24), 1:F(61,48)}
far = {F(1,5):F(-25,36), F(1,3):F(-29,24), F(1,2):F(-3,4), F(3,4):F(-1,3), 1:F(20,9)}
D = F(37,20)


def isolated():
    n = 256
    m = 50
    y = [F(2*j,3*n) for j in range(1,n)]
    width = [ball(2*(1-t)/t).log() for t in y]
    def A(j):
        if not j:
            return ball(F(2,3))
        s = ball(j*D/(2*m))
        return 2*(1+sum(2*cdf(w/(2*s))-1 for w in width))/(3*n)
    z = [A(j) for j in range(2*m)]
    peak = max(z[j] + 2*z[2*m-j-1] for j in range(m))
    require(peak < ball(F(10,9)), peak)
    print("PASS isolated sum", peak.str(12))


if __name__ == "__main__":
    check = setup(3,3)
    check(0,F(0),{0:small})
    check(1,F(1,2),{0:near,1:outer})
    check(3,F(3,4),{2:far})
    for c,d,bound in ((small,0,F(-2,9)), (small,F(3,5),F(-2,9)),
                      (near,0,F(-2,3)), (near,D,F(-2,3)),
                      (outer,F(3,10),0), (far,D,0)):
        value = g(c,d)
        require(value < ball(bound), (d,value,bound))
        print("PASS g", d, value.str(12), "<", str(bound))
    isolated()
