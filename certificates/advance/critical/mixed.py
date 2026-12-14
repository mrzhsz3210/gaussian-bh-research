"""Bounds with two replicated isolated terms and two isolated singletons."""
from chamber import F, setup, g, require, ball, cdf, product
from one4 import coeff
from same3 import length_ratio, scale, upper
from functools import lru_cache

close = coeff("0 0 0 0 0 -33/25 -11/30 -19/50 -4/15 0 0 -1/3")
singles = coeff("0 0 -14/75 -29/50 -16/15 -2/3 0 0 0 0 0 13/6")
cross = coeff("0 0 0 -91/100 -59/120 0 0 0 0 0 0 47/40")
D = F(7,2)
rows = {
    F(1): (close,singles,cross),
    F(0): (coeff("0 0 0 0 0 -9123/5000 -121/5000 0 0 0 -4679/10000 -34993/100000"),
           coeff("0 0 0 -17/20 0 -2/5 -5833/10000 0 -13333/10000 0 0 6667/5000"),
           coeff("0 0 0 0 -2583/5000 -4403/10000 -7993/10000 0 -27/2000 -247/2000 0 7343/5000")),
    F(3,5): (coeff("0 0 0 0 0 -11523/10000 -2599/2500 0 0 0 -119/2500 -42709/100000"),
             coeff("0 -3333/10000 -3333/5000 -7/10 0 -9333/10000 0 0 -5333/10000 0 0 9167/5000"),
             coeff("0 0 -857/10000 -1071/5000 -1869/2000 0 -2777/10000 0 0 0 0 3031/2500")),
    F(4,5): (coeff("0 0 0 0 0 -1 -10133/10000 -213/1000 0 0 -71/500 -44753/150000"),
             coeff("0 -1/2 -4/5 -4/5 0 -4/5 0 0 -1333/5000 0 0 2"),
             coeff("0 0 -1183/5000 -17/400 -41/40 0 -833/5000 0 0 0 0 6171/5000")),
}


def widths(m,a,b,n):
    peak = max(F(2*m,m+2)-a-b,F(m,m+1)-a,F(m,m+2)-b)
    logs = []
    for i in range(1,n):
        y = peak*i/n
        x,z,t = a+b+y, b+y, a+y
        h = length_ratio([(F(m+2,2)*x,(m+2)*(1-x/m)),
                          (F((m+1)*(m+2),m)*z,(m+2)*(1-z/m))])
        h *= length_ratio([((m+1)*t,(m+1)*(1-t/m))])
        logs.append(ball(h).log())
    return peak,logs


@lru_cache(None)
def cap_table(m,limit=70):
    n = 256
    out = []
    choices = [(0,0),(1,0),(2,0),(3,0),(3,1),(4,1),(4,2),(5,2),(5,3),(5,4),(6,5),(6,6)]
    if m >= 2:
        choices += [(3,2),(4,3),(6,4),(7,6),(7,7),(8,8)]
    for i,j in choices:
        a,b = F(m*i,8*(m+1)),F(m*j,8*(m+2))
        top,logs = widths(m,a,b,n)
        def value(k):
            if not k or not top:
                return upper(ball(top))
            return upper(ball(top)*(1+sum(2*cdf(10*w/k)-1 for w in logs))/n)
        out.append((upper(ball(a+b)), [value(k) for k in range(limit+1)]))
    table = [[min(c+w[i]+w[j] for c,w in out) for j in range(limit+1)] for i in range(limit+1)]
    return table,out[0][1]


def cap_low(k):
    # Rank 3 cut <= 6: the initial segment of a duplicate group is short.
    if not k:
        return upper(ball(F(7,6)))
    d = ball(F(k,20))
    z = ball(3).log()/d
    return upper(ball(F(1,2)) + ball(F(2,3))*(cdf(z-d/2)+3*cdf(-z-d/2)))


def cap_high(k):
    # Rank 3 cut > 6, distance < (k+1)/20, threshold 3 harder to reach.
    d = ball(F(k+1,20))
    return upper(ball(F(2,3))*cdf(-ball(2).log()/d+d/2))


def isolated():
    tab,psi = cap_table(1)
    dup,_ = cap_table(2)
    low = [cap_low(k) for k in range(71)]
    high = [cap_high(k) for k in range(35)]
    def profile(j,k,small):
        s = [k if i == j or k == 35 else 69-k for i in range(3)]
        t = [psi[x] for x in s]
        if not small and k < 35:
            t[j] = min(t[j],high[k])
        return s,t,low[s[0]] if small else 2*scale
    paths = [profile(*p) for p in product(range(3),range(36),[False,True])]
    worst = 0
    for (a,x,u),(b,y,v) in product(paths,repeat=2):
        q = min(u,v,dup[a[0]][b[0]])
        q += sum(min(tab[a[i]][b[i]],x[i]+y[i]) for i in (1,2))
        worst = max(worst,q)
    return worst


if __name__ == "__main__":
    require(sum(t*z for t,z in close.items()) == F(-5,3), "anchor")
    require(g(close,F(3,5)) < -ball(F(5,3)), "near")
    peak = isolated()
    costs = max(0,upper(g(singles,D))) + 4*max(0,upper(g(cross,D)))
    require(peak + costs < 2*scale,(peak,costs))
    print("PASS isolated sum",peak,"interaction",costs,"upper gain",peak+costs,"/",scale)
    check = setup(4,0,copies="mixed")
    for mu,(a,b,c) in rows.items():
        check(2,mu,{0:b,1:c,2:a})


