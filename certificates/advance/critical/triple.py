"""A replicated triple plus one isolated truth for the K=6 common cluster."""
from mixed import F, coeff, cap_table, cap_high, scale, require, setup, upper, ball, cdf, g, product

inner = coeff("-81/200 0 0 0 0 -4549/7200 -1093/2880 -541/4800 -59/200 0 0 217/400")
across = coeff("0 0 -1/36 -41/1200 0 -223/1800 -323/720 -157/400 0 -1067/2880 -67/300 4549/4800")
copies = coeff("0 0 0 0 0 0 0 -5/4 -1/3 0 0 -1/12")
fourth = coeff("0 0 -4/45 -14/15 0 0 0 0 0 0 -1/3 52/45")


def low(k):
    if not k:
        return 1350000
    s = ball(F(k,20))
    z = ball(2).log()/s
    return upper(ball(F(3,5)) + ball(F(3,4))*(cdf(z-s/2)+2*cdf(-z-s/2)))


def isolated():
    one,psi = cap_table(1,40)
    three,_ = cap_table(3,40)
    def path(j,k,small):
        x = [k if i == j or k == 20 else 39-k for i in (0,1)]
        y = psi[x[1]]
        if not small and j == 1 and k < 20:
            y = min(y,cap_high(k))
        return x,y,low(x[0]) if small else 2*scale
    paths = [path(*p) for p in product((0,1),range(21),(False,True))]
    return max(min(u,v,three[a[0]][b[0]]) + min(x+y,one[a[1]][b[1]])
               for (a,x,u),(b,y,v) in product(paths,repeat=2))


if __name__ == "__main__":
    d = F(3,5)
    near = max(g(inner,0),g(inner,d)) + max(g(across,0),g(across,F(13,5)))
    require(3*near < -ball(F(4,3)),near)
    print("PASS short fourth distance", (3*near).str(10))
    peak = isolated()
    a = max(upper(g(copies,0)+ball(F(7,6))),upper(g(copies,d)+ball(F(7,6))))
    b = max(upper(g(fourth,2)),0)
    require(peak+3*(a+b)<2*scale,(peak,a,b))
    print("PASS remote fourth distance", peak, a, b, "gain", peak+3*(a+b), "/", scale)
    setup(4,0)(3,F(0),{2:inner,1:across})
    setup(4,0,copies="triple")(3,F(1),{2:copies,1:fourth})

