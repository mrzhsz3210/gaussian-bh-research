"""Four truth directions at pairwise distances of at least 3.9."""
from itertools import permutations
from mixed import F, cap_table, cap_high, scale, upper, require, ball, cdf, g, product
from diameter import far


def low(k):
    if not k:
        return 833334
    s = ball(F(k,20))
    def D(c):
        x = ball(c).log()/s
        return cdf(x-s/2)+c*cdf(-x-s/2)
    return upper(D(6)/2+D(3)/3)


def isolated():
    tab,psi = cap_table(1,78)
    require(3*45*45 <= 78**2 and 8*47*47 <= 3*78**2, "distance constants")
    def path(k,small):
        base = k if k==39 else 77-k
        d = [k,base,max(base,45),max(base,47)]
        t = [psi[j] for j in d]
        if not small and k < 39:
            t[0] = min(t[0],cap_high(k))
        return list(zip(d,t,[low(j) if small else scale for j in d]))
    paths = [path(*p) for p in product(range(40),(False,True))]
    def cap(a,b):
        x,t,u = a
        y,s,v = b
        return min(tab[x][y],t+s,u+v)
    return max(sum(cap(x,y) for x,y in zip(a,b))
               for a in paths for z in paths for b in permutations(z))


if __name__ == "__main__":
    peak = isolated()
    cost = 6*max(0,upper(g(far,F(39,10))))
    require(peak+cost<2*scale,(peak,cost))
    print("PASS isolated sum",peak,"interaction",cost,"gain",peak+cost,"/",scale)
