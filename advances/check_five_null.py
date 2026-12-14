"""A rigorous lower benchmark for s_5(0.05), using a Gaussian Fourier sum.

See five-null.md. No multivariate normal CDF, optimization or Monte Carlo.
Dependencies: Python >= 3.10 and python-flint 0.9.0. All inputs are exact.
"""
from itertools import product
from math import comb
from flint import acb, arb, ctx


def need(ok, message):
    if not ok:
        raise ArithmeticError(message)


def cross(mass, cdf):
    """Polynomial for at least one crossing, also valid for complex masses."""
    n = len(cdf)
    rest = [1] * (n + 1)
    for k in range(n - 1, -1, -1):
        rest[k] = mass ** (n - k) - sum(
            comb(n - k, j - k) * cdf[j - 1] ** (j - k) * rest[j]
            for j in range(k + 1, n + 1)
        )
    return mass**n - rest[0]


def inspect_counts():
    # Base 10 is larger than every possible group count. The monomial
    # for a bin multiset is uniquely determined by the sum of its exponents.
    from collections import Counter

    expected = Counter()
    for bins in product(range(1, 7), repeat=5):
        if any(sum(b <= j for b in bins) >= j for j in range(1, 6)):
            expected[sum(10**(b-1) for b in bins)] += 1

    def multiply(x, y):
        v = Counter()
        for i, a in x.items():
            for j, b in y.items():
                v[i+j] += a*b
        return v

    class Poly(Counter):
        def __pow__(self, n):
            v = Poly({0: 1})
            for _ in range(n):
                v = Poly(multiply(v, self))
            return v

        def __mul__(self, other):
            if isinstance(other, int):
                return Poly({k: other*v for k, v in self.items()})
            return Poly(multiply(self, other))

        __rmul__ = __mul__

        def __add__(self, other):
            v = Poly(self)
            if other != 0:
                v.update(other)
            return v

        __radd__ = __add__

        def __sub__(self, other):
            v = Poly(self)
            v.subtract(other)
            return v

    cdf = [Poly({10**i: 1 for i in range(j)}) for j in range(1, 7)]
    actual = cross(cdf[5], cdf[:5])
    need(actual == expected, 'crossing recursion disagrees with labelled bins')
    print('PASS all 6^5 = 7776 labelled bin assignments and the crossing polynomial')


def evaluate(denominator, extent, bits):
    ctx.prec = bits
    # rho=-1/7. sigma^2=8/7, beta^2=1/3, multiplier^2=8/3.
    sigma = (arb(8)/7).sqrt()
    beta = 1/arb(3).sqrt()
    const = (arb(8)/3).sqrt()
    two = arb(2).sqrt()
    cut = [(arb(j)/50-1).erfinv()*two/sigma for j in range(1, 6)]

    def node(i):
        t = arb(i)/denominator
        w = beta*t
        mass = (-w*w/2).exp()
        # Integral to cut of phi(y)*exp(i*w*y) by completing the square.
        cdf = [mass*(1+(acb(x, -w)/two).erf())/2 for x in cut]
        return (-t*t/2).exp()*cross(mass, cdf).real

    pi = arb.pi()
    total = const*(node(0)+2*sum(node(i) for i in range(1, extent+1)))
    total /= denominator*(2*pi).sqrt()
    # The periodized Gaussian has nonnegative alias terms. Bounding the
    # event by the entire space integrates each such term in closed form.
    ratio = (-(2*pi*denominator)**2*3/16).exp()
    alias = 2*ratio/(1-ratio)
    tail = const*((arb(extent)/denominator)/two).erfc()
    err = tail+alias
    need(total.is_finite() and err < arb('1e-21'), 'truncation or rounding')
    enclosed = (total-err).union(total+err)
    print('step 1/%d, indices +/-%d, bits %d' % (denominator, extent, bits),
          'bound for discarded terms', err.str(7), 'probability', enclosed.str(21))
    return enclosed


def main():
    inspect_counts()
    a = evaluate(4, 40, 192)
    b = evaluate(5, 53, 256)
    need(a.overlaps(b), 'two quadrature enclosures disagree')
    for x in (a, b):
        need(arb(50146173694832666)/10**18 < x < arb(50146173694832667)/10**18,
             'reported enclosure')
    print('PASS s_5(0.05) >= witness > 0.05014617. No mixed upper bound is tested.')


if __name__ == '__main__':
    main()
