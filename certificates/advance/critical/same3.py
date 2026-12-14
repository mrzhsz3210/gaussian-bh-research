"""Two effective alternatives and three arbitrary truths in one cluster."""
from chamber import F, setup, g, require, ball, cdf, product, combinations

small = {1:F(-1,4)}
near = {F(1,3):F(-1,2), F(1,2):F(-4,3), F(3,4):F(-4,3), 1:F(4,3)}
outer = {F(1,2):F(-43,60), F(3,5):F(-11,12), F(2,3):F(-1,80),
         F(3,4):F(-2,3), 1:F(77,48)}
far = {F(1,5):F(-37,54), F(1,4):F(-4,45), F(1,3):F(-11,9), F(1,2):F(-4,5),
       F(3,4):F(-4,15), 1:F(577,270)}
D = F(19,10)
scale = 10**6


def length_ratio(intervals):
    ratio = F(1)
    end = F(0)
    for lo,hi in sorted(intervals):
        if hi > max(end,lo):
            ratio *= hi / max(end,lo)
        end = max(end,hi)
    return ratio


def widths(a,b,n):
    peak = max(F(2,3)-a-b,F(1,2)-a,F(1,3)-b)
    logs = []
    for i in range(1,n):
        y = peak*i/n
        x,z,t = a+b+y, b+y, a+y
        h = length_ratio([(F(3,2)*x,3*(1-x)), (6*z,3*(1-z))])
        h *= length_ratio([(2*t,2*(1-t))])
        logs.append(ball(h).log())
    return peak,logs


def upper(x):
    return int((scale*x).upper().ceil().unique_fmpz())


def caps():
    n = 128
    out = []
    for i,j in product(range(5),repeat=2):
        a,b = F(i,8),F(j,12)
        top,logs = widths(a,b,n)
        def value(k):
            if not k or not top:
                return upper(ball(top))
            return upper(ball(top)*(1+sum(2*cdf(10*w/k)-1 for w in logs))/n)
        out.append((upper(ball(a+b)), [value(k) for k in range(61)]))
    return [[min(c+w[i]+w[j] for c,w in out) for j in range(61)] for i in range(61)]


def isolated():
    tab = caps()
    worst = -10**8
    edges = list(combinations(range(3),2))
    for row in product((38,60),repeat=3):
        d = [[0]*3 for _ in range(3)]
        for (i,j),v in zip(edges,row):
            d[i][j] = d[j][i] = v
        def bounds(k,n):
            return [n if i == k or n == 30 else max(n,d[k][i]-n-1) for i in range(3)]
        for j,p,r in product((0,1),range(31),range(31)):
            a,b = bounds(0,p),bounds(j,r)
            value = sum(tab[x][y] for x,y in zip(a,b))
            # 10 (E I - 5) <= 1 + 8 (value-2) - 0.34 * number of medium edges
            total = scale + 8*(value-2*scale)-340000*row.count(38)
            worst = max(worst,total)
    require(worst < 0,worst)
    print("PASS bound on E I - 5:",worst,"/",10*scale)


if __name__ == "__main__":
    check = setup(3,0)
    check(0,F(0),{0:small})
    check(1,F(1,2),{0:near,1:outer})
    check(3,F(4,5),{2:far})
    for c,d,bound in ((small,0,F(-1,6)), (small,F(3,5),F(-1,6)),
                      (near,D,F(-1,2)), (outer,F(3,10),0),
                      (far,D,F(-34,1000)), (far,3,F(-34,1000))):
        value = g(c,d)
        require(value < ball(bound), (d,value,bound))
        print("PASS g",d,value.str(12),"<",str(bound))
    require(sum(t*z for t,z in near.items()) == F(-1,2), "near at zero")
    isolated()
