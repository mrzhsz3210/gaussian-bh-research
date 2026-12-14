"""Finite inequalities in pairlead.md. No floating-point decision is used."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from flint import arb, ctx

ctx.prec = 112
two = arb(2).sqrt()
L = arb(2).log()


def A(x):
    return arb(x.numerator) / x.denominator


def Q(x):
    return (x / two).erfc() / 2


def prices(gate):
    base = (6, 2 if gate else 3, 2, 0, 0)
    w = [[-100] * 5 for _ in range(5)]
    for i, j, a, b in product(range(5), repeat=4):
        r = max(k for k in range(5) if sum(y < k for y in (i, j, a, b)) >= k)
        score = F(6 * ((i < r) + (j < r)), max(1, r))
        if gate and min(a, b) < 2:
            score -= sum((x == 1) - 3 * (x == 0) for x in (i, j))
        w[i][j] = max(w[i][j], score - base[i] - base[j])
    assert all(x.denominator == 1 for row in w for x in row)
    assert all(w[i][4] == 0 and w[4][i] == 0 for i in range(5))
    assert all(w[i][j] == w[j][i] for i, j in product(range(5), repeat=2))
    print("Gate", gate, "price", [[int(x) for x in row[:4]] for row in w[:4]])
    if gate:
        w[0][0] += 2
    return [(i + 1, j + 1, int((1 + (i < j)) *
             (w[i][j] - w[i+1][j] - w[i][j+1] + w[i+1][j+1])))
            for i in range(4) for j in range(i, 4)]


def rect(i, y, t):
    if not t:
        return arb(i).min(y)
    w = A(t)
    b = (y / i).log() / w
    return i * Q(w/2 - b) + y * Q(w/2 + b)


@lru_cache(None)
def integer_rect(i, j, t):
    return rect(i, arb(j), t)


def table(a, b, coeff, target):
    if sum(w * integer_rect(i, j, a if w > 0 else b)
           for i, j, w in coeff if w) < target:
        return 1
    assert b - a > F(1, 10**6)
    m = (a + b)/2
    return table(a, m, coeff, target) + table(m, b, coeff, target)


@lru_cache(None)
def gate_rect(i, t, x):
    return rect(i, A(x).exp(), t)


def upper(l, r, a, b):
    y = 4 * gate_rect(1, l, b) - gate_rect(2, r, a) - 2
    if a >= F(7, 10):
        y = y.min(Q((A(a)-L)/A(r)-A(r)/2))
    if l > 1:
        c = L/(2*A(l))
        y = y.min(2*Q(A(l)-c) - 4*Q(A(l)+c))
    return y


def check(t, u, T, U, a, b):
    d = min(F(10), u+U)
    if t > U or t+T > 10 or d < F(12, 5):
        return 0
    if upper(t, u, a, b) + upper(T, U, a, b) < 4*Q(A(d)/2):
        return 1
    assert max(u-t, U-T, b-a) > F(1, 10**6)
    dt, dT = u*u - t*t + u-t, U*U - T*T + U-T
    if 2*(b-a) >= max(dt, dT):
        x = (a+b)/2
        return check(t,u,T,U,a,x) + check(t,u,T,U,x,b)
    if dt >= dT:
        m = (t+u)/2
        return check(t,m,T,U,a,b) + check(m,u,T,U,a,b)
    m = (T+U)/2
    return check(t,u,T,m,a,b) + check(t,u,m,U,a,b)


if __name__ == "__main__":
    assert __debug__ and L < A(F(7,10))
    print("Plain price intervals", table(F(0), F(12,5), prices(False), -2))
    print("Gate price intervals", table(F(12,5), F(10), prices(True), 0))
    print("Gate boxes", check(F(0), F(5), F(6,5), F(10), F(-3,2), F(101)))
    print("PASS")
