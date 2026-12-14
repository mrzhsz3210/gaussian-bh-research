"""Four arbitrary truths, two alternatives, exactly one effectively assigned."""
from chamber import F, setup, g, require, ball, cdf

def coeff(row):
    knots = [F(1,6), F(1,5), F(1,4), F(1,3), F(2,5), F(1,2), F(3,5),
             F(2,3), F(3,4), F(4,5), F(5,6), F(1)]
    vals = row.split()
    require(len(vals) == len(knots),row)
    return {t:F(z) for t,z in zip(knots,vals) if F(z)}


pair = coeff("-205/214 0 -40/963 -629/1284 -105/214 -413/642 -1745/1284 0 0 0 0 4/3")
cross = coeff("-9/214 0 0 0 -55/428 0 -315/428 0 0 0 0 1/2")
triple = coeff("-143/645 0 0 -173/2064 -1081/2064 -1741/3096 0 -361/1290 -178/1935 0 0 53/90")
outside = coeff("-881/5160 0 -11/172 0 -1 -2/9 0 0 -106/387 0 -37/129 346/387")
onepair = coeff("-509/900 -391/1080 0 -1/2 -23/72 -37/36 -83/72 0 0 0 0 4/3")
bridge = coeff("-23/180 0 0 0 -139/540 -17/25 -7/60 -37/120 -173/540 0 0 3/2")
otherpair = coeff("-1/3 0 -4/3 0 -5/18 -10/9 -5/18 0 0 0 0 19/9")
allfar = coeff("0 0 0 -17/42 -265/252 -5/6 -5/12 0 0 0 0 79/36")
D = F(33,20)


def vertices():
    check = setup(4,8)
    check(2,F(0),{0:pair,1:cross,2:pair})
    check(3,F(0),{1:outside,2:triple})
    check(2,F(2,3),{0:onepair,1:bridge,2:otherpair})
    check(4,F(2,3),{2:allfar})


def pairs():
    for c,t in [(pair,F(-1,3)),(cross,0),(triple,F(-2,9)),(onepair,F(-1,3))]:
        require(sum(u*v for u,v in c.items()) == t, (c,t))
    for c,d,b in ((pair,F(7,20),F(-2,3)),(pair,D,F(-2,3)),(pair,F(5,2),F(-1,3)),
                  (triple,F(7,10),F(-2,9)),(outside,0,0),(onepair,F(7,20),F(-1,3)),
                  (bridge,D,0),(allfar,D,0)):
        x = g(c,d)
        require(x < ball(b), (c,d,x,b))
        print("PASS g",d,x.str(12),"<",str(b))


def isolated():
    n = 256
    y = [F(2*j,3*n) for j in range(1,n)]
    lengths = [(ball(2*(1-t)/t)*ball(max(1,(1-t)/t))).log() for t in y]
    def cap(k):
        if not k:
            return ball(F(2,3))
        return 2*(1+sum(2*cdf(50*ln/k)-1 for ln in lengths))/(3*n)
    f = [cap(k) for k in range(501)]
    worst = ball(-1)
    for k in range(250,501,10):
        p = max(f[j]+f[k-j-1] for j in range(k))
        val = p + 3*g(otherpair,F(k,100))/2
        val = max(val,p + 3*g(otherpair,F(k+10,100))/2 if k < 500 else p)
        worst = max(worst,val)
    require(worst < ball(F(5,6)), worst)
    print("PASS one pair",worst.str(12),"< 5/6")
    first = max(f[k]+2*f[max(k,164-k)]+f[max(k,249-k)] for k in range(250))
    second = max(f[max(0,164-k)]+f[k]+2*f[max(k,249-k)] for k in range(82,250))
    peak = max(first,second,f[0]+3*f[250])
    require(peak < ball(F(5,3)),peak)
    print("PASS four separated",peak.str(12),"< 5/3")


if __name__ == "__main__":
    pairs()
    isolated()
    vertices()

