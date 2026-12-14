"""Exact finite checks for five_extension.md. Standard Python 3.9 or later.
No sampling, floating-point comparisons, external packages or input data.
"""
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import factorial, isqrt


def check(ok, detail):
    if not ok:
        raise ArithmeticError(detail)


def atan_partial(x, n):
    return sum((-1)**j * x**(2*j + 1) / (2*j + 1) for j in range(n + 1))


def expminus(x, n):
    return sum((-x)**j / factorial(j) for j in range(n + 1))


def integral(x, n):
    return x * sum((-x*x/2)**j / (factorial(j)*(2*j+1)) for j in range(n + 1))


def gaussian_checks():
    # atan(1) = 4 atan(1/5) - atan(1/239). Odd partial sums are lower bounds.
    a, b = F(1, 5), F(1, 239)
    pi_lo = 16*atan_partial(a, 11) - 4*atan_partial(b, 10)
    pi_hi = 16*atan_partial(a, 10) - 4*atan_partial(b, 11)
    cl, cu = F('.39894228'), F('.39894229')
    check(F('3.14') < pi_lo < pi_hi and 2*pi_hi*cl*cl < 1 < 2*pi_lo*cu*cu, 'pi')
    lo, hi = [], []
    for j, k in enumerate((232634, 205374, 188079, 175068, 164485), 1):
        l, r = F(k, 100000), F(k+1, 100000)
        p = F(j, 100)
        check(F(1) < l < r < F('2.33'), 'quantile range')
        check(F(1, 2) - cu*integral(l, 26) > p > F(1, 2) - cl*integral(r, 25), j)
        lo.append(cl*expminus(r*r/2, 25))
        hi.append(cu*expminus(l*l/2, 26))
        if j <= 3:
            check(expminus(l*l/2, 26) < F((72, 136, 181)[j-1], 1000), ('close', j))
    check(hi[0] < F('.027') and max(hi) < F('.104'), 'endpoint densities')
    check(100*(2*hi[0] - lo[1]) < F('.5'), 'D1')
    check(100*(2*hi[1] - lo[0] - lo[2]) < F('.25'), 'D2')
    rho = F('.03')
    x = F('2.33')**2*rho/(1+rho)
    s = expminus(x, 25)
    check(s > 0 and F('1.18')**2 * (1-rho*rho) * s*s > 1, 'copula')
    angle = F('.035')
    check(1 - angle**2/2 + angle**4/24 < F('.9994'), 'angle')
    print('PASS Gaussian quantiles, two conditional gaps, density and angle bounds')


def oracle(b, m):
    return max([F(0)] + [F(j, j+k) for j, v in enumerate(sorted(b), 1)
                        for k in range(m+1) if v <= j+k])


def discrete_checks(n):
    prices = {
        3: {(3,4): F(1,6), (4,4): F(1,2), (4,5): F(1,10), (5,5): F(2,5)},
        4: {(2,3): F(1,6), (3,3): F(2,3), (3,4): F(1,4), (4,4): F(1,4),
            (3,5): F(17,180), (4,5): F(17,180), (5,5): F(31,180)}
    }[n]
    check(sum(v*(1+(i != j)) for (i,j), v in prices.items()) ==
          {3: F(43,30), 4: F(23,10)}[n], 'price sum')
    m = 5 - n
    count = 0
    for b in combinations_with_replacement(range(1,7), n):
        upper = oracle(b, m)
        pair = sum(oracle([i], m) for i in b) + sum(prices.get(e, 0) for e in combinations(b, 2))
        check(upper <= pair, ('pair', b))
        c = [sum(i <= j for i in b) for j in range(6)]
        if n == 4:
            base = F(c[4],20) + F(c[5],5)
            extra = sum(w*c[j]*(n-c[j]) for j,w in enumerate((3,1,2),1))/F(24)
        else:
            base = F(c[3],12) + F(c[4],20) + F(c[5],5)
            extra = sum(c[j]*(n-c[j]) for j in (1,2))/F(6)
        check(upper <= base + extra, ('close', b))
        count += 1
    check(count == {3:56, 4:126}[n], count)
    # Verify the two isolation rules. The one-neighbour charges are additive.
    trials = 0
    for b in product(range(1,7), repeat=n-1):
        charge = ([0,1,1,1,F(1,2),F(1,3),0] if n == 4
                  else [0,1,1,1,1,F(1,2),0])
        isolated = max(b) == 6 and min(b) >= 7-n+1 and (n == 3 or b.count(4) <= 1)
        check(isolated or sum(charge[i] for i in b) >= 1, ('charge', b))
        if isolated:
            for j in range(1,m+2):
                check(oracle((j,*b),m) == F(1,j), ('isolated', b, j))
                check(all(1 + sum(i <= r for i in b) + m < r
                          for r in range(m+2,6)), ('higher ranks', b))
        trials += 1
    print('PASS', n, 'nulls,', count, 'sorted bin types and', trials, 'neighbour vectors')


def moves(t):
    return (int(t[0] > 1 and t[1] == 1), int(t[0] == 3 and t[1] <= 2),
            int(t[1] == 3 and t[2] <= 2))


def switch_checks():
    # Alternative labels 1,2,3 respectively mean <=2h, (2h,3h], >3h.
    count = 0
    for x,y in product(product(range(1,4), repeat=3), repeat=2):
        loss6 = 0
        for j, (s,t) in enumerate(zip(x,y),1):
            bins = sorted([j,s+1,t+1])
            r = max([0]+[k for k,b in enumerate(bins,1) if b <= k])
            loss6 += 6//j - (6//r if j <= r else 0)
        a,b,c = moves(x)
        d,e,f = moves(y)
        check(loss6 >= max(0, 1-a-c, 1-d-f, 1-c-f, 2-b-e-2*(c+f),
                           5-3*(a+d)-4*(b+e)-2*(c+f)), (x,y))
        count += 1
    check(count == 729, count)
    # Upward round sqrt to the next multiple of 1/10^6.
    N, S = 64, 10**6
    g = []
    for i in range(1,N+1):
        if i == N:
            g.append((F(1), F(1)))
            continue
        t = F(1 + isqrt((S*S*i)//(N-i)), S)
        check(t*t >= F(i,N-i), ('sqrt', i))
        g.append((min(F(1), t/5), min(F(1), t/10)))
    p = F('.89')
    low = 1
    for i,(a,b) in enumerate(g):
        for j,(c,d) in enumerate(g):
            loss = max(0, p-a-b, p-c-d, p-b-d, 2*p-a-c-2*(b+d),
                       5*p-7*(a+c)-2*(b+d))
            low = min(low, F(loss, 6) + F('.64') * F(i+j, N))
    check(low >= F('.66'), low)
    print('PASS 729 switching paths, 4096 closed rectangles, intercept >=', low)


def final_checks():
    # Polynomial P(u)=225-13225u+783000u^2-810000u^3.
    check(13225**2 < 4*225*378000, 'P first half')
    check(783000 - 810000*F(14,15) == 27000 and 27000//2 > 13225, 'P second half')
    loss = F('.03')*F('1.18')*F('.027')*F('.104') / F('.01')
    check(1 - 3*(F(23,600)+loss) >= F('.855'), 'P4')
    check(1 - 2*(F(9,200)+loss) >= F('.89'), 'P3')
    f4 = F('.01') * (6+F('.138')*F('1.18')-4*F('.42')+F('.45')*F('1.09'))
    f3 = F('.01') * (F('5.5')+F('.043')*F('1.18')-3*F('.66')+2*F('.64')*F('1.06'))
    check((f4,f3) == (F('.0497334'), F('.0492754')), 'small-correlation bounds')
    w = F('.035')/F('3.14')
    h4 = F('.048')+6*w*(F('.072')/8+F('.136')/24+F('.181')/12)
    h3 = F('.0435')+3*w*(F('.072')+F('.136'))/6
    check(h4 < F('.04999') and h3 < F('.04466'), 'close-correlation bounds')
    check(2*F('.01')*sum(F(1,j) for j in range(1,6)) < F('.04999'), 'n<=2')
    print('PASS small correlations n=4,3', f4, f3)
    print('PASS close correlations n=4,3', h4, h3)


if __name__ == '__main__':
    gaussian_checks()
    for n in (3,4):
        discrete_checks(n)
    switch_checks()
    final_checks()
