"""Independent rigorous FDR enclosures for rounded two-factor examples."""
from fractions import Fraction as F
from flint import arb, ctx

ctx.prec = 80
root2 = arb(2).sqrt()


def ball(x):
    return arb(x.numerator) / x.denominator


def quantile(u):
    return root2*(2*u-1).erfinv()


def payoff(i, j, mixed):
    # U,U,V,3h if U>2h else U,U,V,1; or all-null U,U,V,V.
    values = [i, i, j, (3 if i > 2 else 5) if mixed else j]
    r = max([0]+[k for k, v in enumerate(sorted(values), 1) if v <= k])
    return F(sum(v <= r for v in values[:3 if mixed else 4]), max(r, 1))


def enclose(q, rho, mixed, pieces=8192):
    h, r = ball(q)/4, ball(rho)
    sd = (1-r*r).sqrt()
    edges = [i*h for i in range(5)] + [arb(1)]
    z = [quantile(x) for x in edges[1:-1]]
    total = arb(0)
    for i in range(1, 6):
        f = [payoff(i, j, mixed) for j in range(1, 6)]
        delta = [ball(a-b) for a, b in zip(f, f[1:])]
        width = edges[i]-edges[i-1]
        total += width*ball(f[-1])
        if not any(f[j] != f[j+1] for j in range(4)):
            continue
        # Negative correlation: every conditional CDF increases with U.
        vals = arb(0)
        for k in range(1, pieces):
            x = quantile(edges[i-1]+width*k/pieces)
            vals += sum(d*((t-r*x)/(sd*root2)).erfc() for d, t in zip(delta, z))
        inner = (pieces-1)*sum(delta)-vals/2
        # Each integral lies between the left and right rectangle sums.
        end = arb(0)
        for d, t in zip(delta, z):
            left = arb(0) if i == 1 else ((r*z[i-2]-t)/(sd*root2)).erfc()/2
            right = arb(1) if i == 5 else ((r*z[i-1]-t)/(sd*root2)).erfc()/2
            end += d*left.union(right)
        total += width*(inner+end)/pieces
    return total/ball(q)


if __name__ == "__main__":
    for level, corr in [(".05", "-.20"), (".30", "-.495"), (".40", "-.648"),
                        (".50", "-.808"), (".52", "-.896")]:
        q, rho = F(level), F(corr)
        mix = enclose(q, rho, True)
        glob = enclose(q, rho, False)
        if not mix < glob or (level == ".52" and not mix > 1):
            raise ArithmeticError((q, rho, mix, glob))
        print(level, corr, "mixed/q", mix.str(12, more=True), "global/q",
              glob.str(12, more=True), flush=True)
    print("PASS")

