"""Exact eight-test BH check, valid simultaneously for 0 < q < 1/2.

Only the Python standard library is required. Run with python check_eight.py.
Use h = q/8. Each interval length is encoded as a + b*h and each
rectangle area as a polynomial of degree at most two. Each p-value is
represented by its first passing rank in 1,...,8, or 9 if it never passes.
All boundary points in the two independent uniforms have probability zero.
"""

from fractions import Fraction as F
from math import factorial


def bins():
    """Yield (length coefficients, rank of U, rank of 1-U)."""
    for j in range(1, 9):
        yield (0, 1), j, 9          # (j-1)h < U < jh
    yield (1, -16), 9, 9           # 8h < U < 1-8h
    for j in range(1, 9):
        yield (0, 1), 9, j          # (j-1)h < 1-U < jh


def alternative(u, complement):
    return complement if u <= 3 else min(complement, 5)


def bh_fdp(ranks, true_count):
    """Each entry is a first passing rank. The true nulls come first."""
    ordered = sorted(ranks)
    r = max((i for i, rank in enumerate(ordered, 1) if rank <= i), default=0)
    if not r:
        return F(0)
    if sum(x <= r for x in ranks) != r:
        raise ArithmeticError("BH count mismatch")
    return F(sum(x <= r for x in ranks[:true_count]), r)


def integrate(global_null=False):
    """Integrate by summing independent rectangle probabilities."""
    total = [F(0), F(0), F(0)]
    for (a, b), u, cu in bins():
        for (c, d), v, cv in bins():
            p = [u] * 3 + [v] * 3
            if global_null:
                p.extend([cu, cv])
                score = bh_fdp(p, 8)
            else:
                p.extend([alternative(u, cu), alternative(v, cv)])
                score = bh_fdp(p, 6)
            for i, area in enumerate((a*c, a*d + b*c, b*d)):
                total[i] += score * area
    return tuple(total)


def verify(condition, label):
    if not condition:
        raise ArithmeticError(label)


def main():
    coeff_h = integrate()
    coeff_q = tuple(x / 8**i for i, x in enumerate(coeff_h))
    verify(coeff_h == (0, F(42, 5), -F(2643, 140)), "mixed polynomial in h")
    verify(coeff_q == (0, F(21, 20), -F(2643, 8960)), "mixed polynomial in q")
    verify(integrate(True) == (0, 8, 0), "same-matrix global null")
    print("PASS: 17 x 17 rectangles, exact on 0 < q < 1/2")
    print("Mixed FDR = 42*h/5 - 2643*h^2/140 = 21*q/20 - 2643*q^2/8960")
    print("Same-matrix global-null rejection probability = q")

    # Rational arithmetic for the constants in the analytic comparison.
    # Inputs proved in the note: the normal Mills lower bound, pi < 22/7,
    # and the all-matrix bound of highdim.md (1). This section does not
    # independently prove those inputs.
    e_partial = sum(F(1, factorial(k)) for k in range(7))
    e_upper = e_partial + F(1, factorial(7)) * F(8, 7)
    verify(F(27, 10) < e_partial < e_upper < F(272, 100), "e bounds")
    verify(F(272, 100)**5 < 13**2, "exp(5/2) < 13")
    verify(2 * F(22, 7) < F(8, 3)**2, "sqrt(2*pi) < 8/3")
    verify(sum(F(7, 10)**j / factorial(j) for j in range(4)) > 2, "log(2)")
    t = F(11, 5)
    q_max = F(1, 100)
    verify(t*t/2 < F(5, 2), "exponent")
    verify(t / ((1 + t*t) * F(8, 3) * 13) > q_max, "normal tail lower bound")
    sum_bound = (2 * sum(range(2, 5)) + 3 * sum(range(5, 9))) * F(7, 10)
    upper = 1 + F(7, 8) * q_max * sum_bound / (F(27, 10) * t*t)
    lower = coeff_q[1] + coeff_q[2] * q_max
    verify(upper == F(1138, 1089) < F(1045, 1000) < F(1047, 1000) < lower,
           "strict separation")
    print("PASS: for 0 < q <= 1/100, global upper =", upper,
          "< mixed lower =", lower, "(both divided by q)")


if __name__ == "__main__":
    main()
