"""Both alternatives and four truths in one cluster, at short or long distances."""
from chamber import F, setup, g, require, ball, cdf, product
from one4 import coeff
from same3 import widths, scale, upper

near = coeff("-241/500 0 0 0 0 -59/200 -291/500 -56/125 0 0 -237/1000 4241/5000")
far = coeff("0 0 -9/55 -17/44 -41/33 -2/3 0 0 0 0 0 13/6")
D = F(9,2)


def cap_table():
    n = 256
    out = []
    for i,j in [(1,0),(2,0),(2,1),(3,1),(3,2),(4,2),(4,3),(4,4),(5,4),(5,5),(6,6)]:
        a,b = F(i,12),F(j,18)
        top,logs = widths(a,b,n)
        def value(k):
            if not k or not top:
                return upper(ball(top))
            return upper(ball(top)*(1+sum(2*cdf(10*w/k)-1 for w in logs))/n)
        out.append((upper(ball(a+b)), [value(k) for k in range(91)]))
    return [[min(c+w[i]+w[j] for c,w in out) for j in range(91)] for i in range(91)]


def separated():
    cap = cap_table()
    def bound(p,r):
        a,b = 89-p,89-r
        return max(cap[p][r]+3*cap[a][b], cap[p][b]+cap[a][r]+2*cap[a][b])
    peak = max(bound(p,r) for p,r in product(range(45),repeat=2))
    total = peak + 6*max(0,upper(g(far,D)))
    print("PASS isolated cap",peak,"overall gain",total,"/",scale)
    require(total < 2*scale,total)


if __name__ == "__main__":
    for d in [0,F(11,5)]:
        x = g(near,d)
        require(x < -ball(F(2,9)),(d,x))
        print("PASS inside",d,x.str(12))
    separated()
    verify = setup(4,0)
    verify(0,F(0),{0:near})
    verify(4,F(1),{2:far})
